/* afc_ref.c - 1:1 C transcription of adaptive_feedback_canceller_config::process()
 * (mha/plugins/adaptive_feedback_canceller), identity forward path.
 * Mirrors MHASignal::delay_t, MHASignal::ringbuffer_t (ntaps+1 storage),
 * MHAFilter::filter_t exactly, to validate the optimized afc_port.c. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <math.h>

static void friendly(float *x){
    if (!(-FLT_MAX <= *x && *x <= FLT_MAX)) { *x = 0.0f; return; }
    if (*x > 0.0f && *x < FLT_MIN) *x = 0.0f;
    if (*x < 0.0f && *x > -FLT_MIN) *x = 0.0f;
}
static void friendly_lim(float *x){
    if (*x > 1.0e20) *x = 1.0e20;
    if (*x < -1.0e20) *x = -1.0e20;
}

/* MHASignal::delay_t */
typedef struct { unsigned *delays,*pos; float **buf; unsigned C; } delay_t;
static delay_t delay_new(int d,unsigned C){
    delay_t t; t.C=C; t.delays=calloc(C,sizeof(unsigned)); t.pos=calloc(C,sizeof(unsigned));
    t.buf=calloc(C,sizeof(float*));
    for(unsigned ch=0;ch<C;ch++){ t.delays[ch]=d; t.buf[ch]=calloc(d+1,sizeof(float)); }
    return t;
}
static void delay_proc(delay_t*t,float*s,unsigned fr){
    for(unsigned ch=0;ch<t->C;ch++){ if(t->delays[ch]){
        for(unsigned k=0;k<fr;k++){ unsigned idx=ch+t->C*k;
            float tmp=t->buf[ch][t->pos[ch]];
            t->buf[ch][t->pos[ch]]=s[idx]; s[idx]=tmp;
            t->pos[ch]++; if(t->pos[ch]>=t->delays[ch]) t->pos[ch]=0; } } }
}

/* MHAFilter::filter_t (A identity, len_B=ntaps) per channel; state double */
typedef struct { double *B,*st; unsigned nt; } filt_t;
static filt_t filt_new(unsigned nt){ filt_t f; f.nt=nt; f.B=calloc(nt,sizeof(double));
    f.st=calloc(nt,sizeof(double)); return f; } /* ref zeroes B[0] (afc.cpp:82) */
static void filt_block(filt_t*f,const float*src,float*dst,unsigned fr){
    for(unsigned k=0;k<fr;k++){
        for(unsigned n=f->nt-1;n>0;n--) f->st[n]=f->st[n-1];
        f->st[0]=src[k];
        {   /* make_friendly_number(double&) */
            if (!(-DBL_MAX <= f->st[0] && f->st[0] <= DBL_MAX)) f->st[0] = 0.0;
            if (f->st[0] > 0.0 && f->st[0] < DBL_MIN) f->st[0] = 0.0;
            if (f->st[0] < 0.0 && f->st[0] > -DBL_MIN) f->st[0] = 0.0;
        }
        float dest=0.0f;
        for(unsigned n=0;n<f->nt;n++) dest=(float)((double)dest + f->st[n]*f->B[n]);
        dest/=1.0f;
        friendly(&dest);
        dst[k]=dest;
    }
}

/* MHASignal::ringbuffer_t: storage ntaps+1 frames, prefilled ntaps */
typedef struct { float *b; unsigned N,C,read,write; } ring;
static ring ring_new(unsigned frames,unsigned C,unsigned prefill){
    ring r; r.N=frames+1U; r.C=C; r.read=0; r.write=prefill;
    r.b=calloc((size_t)r.N*C,sizeof(float)); return r;
}
static unsigned ring_contained(ring*r){ return (r->write + r->N - r->read)%r->N; }
static float ring_value(ring*r,unsigned fr,unsigned ch){ return r->b[((fr+r->read)%r->N)*r->C+ch]; }
static void ring_discard(ring*r,unsigned n){ r->read=(r->read+n)%r->N; }
static void ring_write1(ring*r,const float*fr_ch){
    for(unsigned ch=0;ch<r->C;ch++) r->b[r->write*r->C+ch]=fr_ch[ch];
    r->write=(r->write+1)%r->N;
}

static unsigned ch0(unsigned kf,unsigned C){ return 0 + C*kf; }
int main(int argc,char**argv){
    const unsigned ntaps=32, FR=64, C=1;
    const float stepsize=0.01f, min_const=1e-20f;
    const int d_fwd=16, d_rt=128-64, d_upd=128-1;
    const unsigned n_no_update=2;

    FILE*f=fopen(argv[1],"rb"); fseek(f,0,SEEK_END); long sz=ftell(f); fseek(f,0,SEEK_SET);
    char *raw=malloc(sz); fread(raw,1,sz,f); fclose(f);
    unsigned datasz=*(unsigned*)(raw+40); unsigned frames=datasz/4/C;
    float *mic=malloc((size_t)frames*C*4); memcpy(mic,raw+44,(size_t)frames*C*4);

    float *ERRsig=calloc(FR*C,4), *forward=calloc(FR*C,4), *LSout=calloc(FR*C,4);
    float *white_LS=calloc(FR*C,4), *FBsig=calloc(FR*C,4), *LSbuf=calloc(FR*C,4);
    delay_t dp=delay_new(d_fwd,C), du=delay_new(d_upd,C), dr=delay_new(d_rt,C);
    filt_t *FBfilt=malloc(C*sizeof(filt_t));
    for(unsigned ch=0;ch<C;ch++) FBfilt[ch]=filt_new(ntaps);
    ring rb=ring_new(ntaps,C,ntaps);
    float *smpl=calloc(C,sizeof(float));
    float *pw=calloc(FR,4), *es=calloc(FR,4);
    float *outall=calloc((size_t)frames*C,4);
    unsigned no_update_count=0;

    
    FILE *dbg = (argc>3)? fopen(argv[3],"w") : NULL;
    fprintf(stderr,"loop: frames=%u FR=%u C=%u datasz=%u\n",frames,FR,C,datasz);
    unsigned nblk_run=0;
    for(unsigned blk=0; blk+FR<=frames; blk+=FR){
        nblk_run++;
        if(blk/FR<4) fprintf(stderr,"ENTER blk=%u (b%u)\n",blk,blk/FR);
        const float *MIC=&mic[(size_t)blk*C];
        /* ERRsig.copy(MICsig); ERRsig -= FBsig_estim; */
        for(unsigned i=0;i<FR*C;i++) ERRsig[i]=MIC[i]-FBsig[i];
        /* forward_sig.copy(ERRsig); delay_forward_path.process(&forward_sig); */
        memcpy(forward,ERRsig,(size_t)FR*C*4);
        delay_proc(&dp,forward,FR);
        /* LSsig = identity(forward) */
        memcpy(LSbuf,forward,(size_t)FR*C*4);
        /* LSsig_output.copy(*LSsig) */
        memcpy(LSout,LSbuf,(size_t)FR*C*4);
        /* white_MICsig (unused in update), white_LSsig.copy(*LSsig) */
        memcpy(white_LS,LSbuf,(size_t)FR*C*4);
        /* white_ERRsig.copy(ERRsig) -- stays == ERRsig */
        /* delay_update.process(&white_LSsig) */
        delay_proc(&du,white_LS,FR);

        for(unsigned kf=0;kf<FR;kf++){
            for(unsigned ch=0;ch<C;ch++){
                float power=0.0f;
                for(unsigned tap=0;tap<ntaps;tap++){
                    float v=ring_value(&rb,tap,ch);
                    power=(float)((double)power + (double)v*(double)v);
                }
                float werr=ERRsig[ch+C*kf];   /* white_ERRsig == ERRsig */
                float estim=stepsize*werr/(power+min_const);
                pw[kf]=power; es[kf]=estim;
                if(no_update_count>=n_no_update){
                    for(unsigned tap=0;tap<ntaps;tap++){
                        float v=ring_value(&rb,ntaps-tap-1,ch);
                        /* C++ B[tap] += estim_err * value(): the multiply is
                         * contracted into the double accumulation by the ref
                         * build (exact float*float product in double) */
                        double b=FBfilt[ch].B[tap]+(double)estim*(double)v;
                        if (b > 1.0e20) b = 1.0e20; if (b < -1.0e20) b = -1.0e20;
                        FBfilt[ch].B[tap]=b;
                    }
                }
                smpl[ch]=white_LS[ch+C*kf];
            }
            ring_discard(&rb,1);
            ring_write1(&rb,smpl);
        }
        if(blk/FR<4){
            fprintf(stderr,"blk%u: ERR[0..2]=%g,%g,%g FBsig[0..2]=%g,%g,%g LSbuf[0..2]=%g,%g,%g B[0]=%g B[1]=%g\n",
                blk,ERRsig[0],ERRsig[1],ERRsig[2],FBsig[0],FBsig[1],FBsig[2],LSbuf[0],LSbuf[1],LSbuf[2],FBfilt[0].B[0],FBfilt[0].B[1]);
        }
        /* delay_roundtrip.process(LSsig) */
        delay_proc(&dr,LSbuf,FR);
        if(blk/FR<4) fprintf(stderr,"blk%u post-rt: LSbuf[0]=%g\n",blk,LSbuf[0]);
        /* FBsig_estim = FIR(LSsig) per channel */
        for(unsigned ch=0;ch<C;ch++)
            filt_block(&FBfilt[ch],&LSbuf[ch],(float*)&FBsig[ch],FR);
        /* (strided by C) */
        if(no_update_count<n_no_update) no_update_count++;
        memcpy(&outall[(size_t)blk*C],LSout,(size_t)FR*C*4);
        if(dbg){
            for(unsigned kf=0;kf<FR;kf++) fprintf(dbg,"%.17g%c",ERRsig[ch0(kf,C)],kf==FR-1?'\n':'\t');
            for(unsigned kf=0;kf<FR;kf++) fprintf(dbg,"%.17g%c",pw[kf],kf==FR-1?'\n':'\t');
            for(unsigned kf=0;kf<FR;kf++) fprintf(dbg,"%.17g%c",es[kf],kf==FR-1?'\n':'\t');
            for(unsigned tap=0;tap<ntaps;tap++) fprintf(dbg,"%.17g%c",FBfilt[0].B[tap],tap==ntaps-1?'\n':'\t');
        }
    }
    /* write float32 wav */
    FILE*o=fopen(argv[2],"wb");
    long dsz=(long)frames*C*4;
    unsigned fsz=16; unsigned short fmt=3,ch=C,sb=32;
    unsigned sr=44100,br=sr*4,ba=4; long rsz=36+dsz;
    fwrite("RIFF",1,4,o); fwrite(&rsz,4,1,o); fwrite("WAVEfmt ",1,8,o);
    fwrite(&fsz,4,1,o);
    fwrite(&fmt,2,1,o); fwrite(&ch,2,1,o); fwrite(&sr,4,1,o); fwrite(&br,4,1,o);
    fwrite(&ba,2,1,o); fwrite(&sb,2,1,o); fwrite("data",1,4,o); fwrite(&dsz,4,1,o);
    fwrite(outall,1,dsz,o); fclose(o);
    fprintf(stderr,"afc_ref done: %u frames, blocks run: %u\n",frames,nblk_run);
    return 0;
}
