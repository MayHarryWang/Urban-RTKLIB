//
// Created by Cheng-Wei Wang on 2025/5/21.
//
#include "../include/rtklib.h"

#if 0
static const char rcsid[]="$Id:$";
#endif

#define MIN_AMB_RES 4         /* min number of ambiguities for ILS-AR */
#define MIN_ARC_GAP 300.0     /* min arc gap (s) */
#define CONST_AMB   0.001     /* constraint to fixed ambiguity */

#define LOG_PI      1.14472988584940017 /* log(pi) */
#define SQRT2       1.41421356237309510 /* sqrt(2) */

#define MIN(x,y)    ((x)<(y)?(x):(y))
#define MAX(x,y)    ((x)>(y)?(x):(y))
#define SQR(x)      ((x)*(x))
#define SQRT(x)     ((x)<=0.0||(x)!=(x)?0.0:sqrt(x))
#define ROUND(x)    (int)floor((x)+0.5)
#define SWAP_I(x,y) do {int    _tmp=x; x=y; y=_tmp;} while (0)
#define SWAP_D(x,y) do {double _tmp=x; x=y; y=_tmp;} while (0)

/* number and index of states */
#define NF(opt)     ((opt)->ionoopt==IONOOPT_IFLC?1:(opt)->nf)
#define NP(opt)     ((opt)->dynamics?9:(opt)->doppler_vel?6:3)      /* Doppler aiding state number */
#define NC(opt)     (NSYS)
#define NCd(opt)    ((opt)->doppler_vel?1:0)                        /* Clock drift */
#define NT(opt)     ((opt)->tropopt<TROPOPT_EST?0:((opt)->tropopt==TROPOPT_EST?1:3))
#define NI(opt)     ((((opt)->ionoopt!=IONOOPT_EST)&&((opt)->ionoopt!=IONOOPT_EST_ADPT))?0:MAXSAT)
#define ND(opt)     ((opt)->nf>=3?1:0)
#define NR(opt)     (NP(opt)+NC(opt)+NCd(opt)+NT(opt)+NI(opt)+ND(opt))
#define NB(opt)     (NF(opt)*MAXSAT)
#define IB(s,f,opt) (NR(opt)+MAXSAT*(f)+(s)-1)

/* complementaty error function (ref [1] p.227-229) --------------------------*/
static double q_gamma(double a, double x, double log_gamma_a);
static double p_gamma(double a, double x, double log_gamma_a)
{
    double y,w;
    int i;

    if (x==0.0) return 0.0;
    if (x>=a+1.0) return 1.0-q_gamma(a,x,log_gamma_a);

    y=w=exp(a*log(x)-x-log_gamma_a)/a;

    for (i=1;i<100;i++) {
        w*=x/(a+i);
        y+=w;
        if (fabs(w)<1E-15) break;
    }
    return y;
}
static double q_gamma(double a, double x, double log_gamma_a)
{
    double y,w,la=1.0,lb=x+1.0-a,lc;
    int i;

    if (x<a+1.0) return 1.0-p_gamma(a,x,log_gamma_a);
    w=exp(-x+a*log(x)-log_gamma_a);
    y=w/lb;
    for (i=2;i<100;i++) {
        lc=((i-1-a)*(lb-la)+(i+x)*lb)/i;
        la=lb; lb=lc;
        w*=(i-1-a)/i;
        y+=w/la/lb;
        if (fabs(w/la/lb)<1E-15) break;
    }
    return y;
}
static double f_erfc(double x)
{
    return x>=0.0?q_gamma(0.5,x*x,LOG_PI/2.0):1.0+p_gamma(0.5,x*x,LOG_PI/2.0);
}
/* confidence function of integer ambiguity ----------------------------------*/
static double conffunc(int N, double B, double sig)
{
    double x,p=1.0;
    int i;

    x=fabs(B-N);
    for (i=1;i<8;i++) {
        p-=f_erfc((i-x)/(SQRT2*sig))-f_erfc((i+x)/(SQRT2*sig));
    }
    return p;
}
/* wave length of LC (m) -----------------------------------------------------*/
static double lam_LC(const obsd_t *obs, const nav_t *nav, int i, int j, int k)
{
    const double f1=sat2freq(obs->sat,obs->code[0],nav),
                 f2=sat2freq(obs->sat,obs->code[1],nav),
                 f5=sat2freq(obs->sat,obs->code[2],nav);

    return CLIGHT/(i*f1+j*f2+k*f5);
}
/* noise variance of LC (m) ----------------------------------------------------*/
static double var_LC(const obsd_t *obs, const nav_t *nav, int i, int j, int k, double sig)
{
    const double f1=sat2freq(obs->sat,obs->code[0],nav),
                 f2=sat2freq(obs->sat,obs->code[1],nav),
                 f5=sat2freq(obs->sat,obs->code[2],nav);

    return (SQR(i*f1)+SQR(j*f2)+SQR(k*f5))/SQR(i*f1+j*f2+k*f5)*SQR(sig);
}
static void searchosb(const gtime_t obs_time, const nav_t *nav, const int sat, const int sys,
                        const int code, double *cb, double *pb)
{
    int i,j,k,index,code_ix;
    const double frq=sat2freq(sat,code,nav);
    char str[32];
    time2str(obs_time,str,2);
    trace(4,"searchosb time : %s\n",str);

    /* binary search */
    for (i=0,j=nav->nosb-1;i<j;) {
        k=(i+j)/2;
        if (timediff(nav->osb[k].ts,obs_time)<0.0) i=k+1; else j=k;
    }
    index=i<=0?0:i-1;

    code_ix=osb2list(sys,code);

    if (cb) {
        *cb = nav->osb[index].c_osb[sat-1][code_ix];
    }
    /* convert into cycle */
    if (pb && frq) {
        *pb = nav->osb[index].l_osb[sat-1][code_ix] * frq / CLIGHT;
    }

}
/* Narrow lane (cycle) ---------------------------------------------------------*/
static double nlane(rtk_t *rtk, const obsd_t *obs, const nav_t *nav)
{
    double frq1;
    int ix1;
    frq1 = sat2freq(obs->sat,obs->code[0],nav);
    ix1  = IB(obs->sat,0,&rtk->opt);
    if (frq1==0.0||rtk->x[ix1]==0.0) {
        return 0.0;
    }
    /* return N_NL=N1-N2 */
    return rtk->x[ix1]*frq1/CLIGHT;
}
/* Wide lane (cycle) -----------------------------------------------------------*/
static double wlane(rtk_t *rtk, const obsd_t *obs, const nav_t *nav)
{
    double frq1,frq2;
    int ix1,ix2;
    frq1 = sat2freq(obs->sat,obs->code[0],nav);
    frq2 = sat2freq(obs->sat,obs->code[1],nav);
    ix1  = IB(obs->sat,0,&rtk->opt);
    ix2  = IB(obs->sat,1,&rtk->opt);
    if (frq1==0.0||frq2==0.0||rtk->x[ix1]==0.0||rtk->x[ix2]==0.0) {
        return 0.0;
    }
    /* return N_WL=N1-N2 */
    return (rtk->x[ix1]*frq1-rtk->x[ix2]*frq2)/CLIGHT;
}
/* Extra Wide lane (cycle) -----------------------------------------------------*/
static double ewlane(rtk_t *rtk, const obsd_t *obs, const nav_t *nav)
{
    double frq1,frq2;
    int ix1,ix2;
    frq1 = sat2freq(obs->sat,obs->code[1],nav);
    frq2 = sat2freq(obs->sat,obs->code[2],nav);
    ix1  = IB(obs->sat,1,&rtk->opt);
    ix2  = IB(obs->sat,2,&rtk->opt);
    if (frq1==0.0||frq2==0.0||rtk->x[ix1]==0.0||rtk->x[ix2]==0.0) {
        return 0.0;
    }
    /* return N_WL=N2-N3 */
    return (rtk->x[ix1]*frq1-rtk->x[ix2]*frq2)/CLIGHT;
}
/* generate satellite SD (single-difference) -----------------------------------*/
static int gen_sat_sd(rtk_t *rtk, const obsd_t *obs, int n, const int *exc,
                      const double *azel, int f, int *sat1, int *sat2, int *frq)
{
    int sys[NSYS],s=0;
    double elmask,el[MAXOBS];
    int i,j,k,m,ns=0,sat[MAXOBS];

    if(rtk->opt.arsys & SYS_GPS) sys[s++]=SYS_GPS;
    if(rtk->opt.arsys & SYS_GAL) sys[s++]=SYS_GAL;
    if(rtk->opt.arsys & SYS_QZS) sys[s++]=SYS_QZS;
    sys[s]=0;

    elmask=MAX(rtk->opt.elmaskar,rtk->opt.elmin);

    for (i=0;sys[i];i++) { /* for each system */
        /* sort by elevation angle */
        for (j=m=0;j<n;j++) {
            if (exc[j]||!(satsys(obs[j].sat,NULL)&sys[i])||
                !rtk->ssat[obs[j].sat-1].vsat[f]||azel[1+j*2]<elmask) continue;
            /* check L1 L2 P1 P2 */
            if (obs[j].L[f]==0.0) continue;
            sat[m]=obs[j].sat;
            el[m++]=azel[1+j*2];
        }
        for (j=0;j<m-1;j++) for (k=j+1;k<m;k++) {
            if (el[j]>=el[k]) continue;
            SWAP_I(sat[j],sat[k]); SWAP_D(el[j],el[k]);
        }
        /* generate SD referenced to max elevation angle */
        for (j=1;j<m;j++) {
            sat1[ns]=sat[j];
            sat2[ns]=sat[0];
            frq[ns++]=f;
        }
    }
    return ns; /* # of SD */
}
/* write debug trace for PAR -------------------------------------------------*/
static void write_trace1(rtk_t *rtk, const double *Z, const double *a,
                         const double *Q, int na, const int *sat1,
                         const int *sat2, const int *frq)
{
    const char freq[]="125678";
    char buff[1024],s[32],*p=buff;
    int i,j;

    trace(2,"EPOCH=%s NFIX=%d\n",time_str(rtk->sol.time,0),rtk->nfix);

    for (i=0,p=buff;i<na;i++) {
        satno2id(sat1[i],s); p+=sprintf(p,"%s ",s);
    }
    trace(2,"     %s          Z*a     STD\n",buff);
    for (i=0,p=buff;i<na;i++) {
        satno2id(sat2[i],s); p+=sprintf(p,"%s ",s);
    }
    trace(2,"     %s         (cyc)   (cyc)\n",buff);
    for (i=0,p=buff;i<na;i++) {
        p+=sprintf(p,"L%c  ",freq[frq[i]]);
    }
    trace(2,"      %s\n",buff);
    for (i=na-1;i>=0;i--) {
        p=buff;
        p+=sprintf(p,"%3d: ",na-i);
        for (j=0;j<na;j++) p+=sprintf(p,"%3.0f ",Z[j+i*na]);
        p+=sprintf(p,"%14.3f %7.3f",a[i],sqrt(Q[i+i*na]));
        trace(2,"%s\n",buff);
    }
    trace(2,"%3s: %7s %9s (%9s/%9s) [ N1 N2 ... NN ]\n","FIX","STD-POS","RATIO",
          "S1","S2");
}
static void write_trace2(rtk_t *rtk, const double *x, const double *P,
                         const double *a, const double *N, const double *D,
                         int na, const double *s)
{
    double *xp,*Pp,b[256],R[256*256]={0},std[3];
    char buff[1024],*p=buff;
    int i;

    xp=mat(rtk->nx,1); Pp=mat(rtk->nx,rtk->nx);
    matcpy(xp,x,rtk->nx,1);
    matcpy(Pp,P,rtk->nx,rtk->nx);
    for (i=0;i<na;i++) {
        b[i]=N[i]-a[i];
        R[i+i*na]=SQR(CONST_AMB);
    }
    for (i=na-1;i>=0;i--) {
        p+=sprintf(p,"%s%d",i==na-1?"":" ",(int)N[i]);
    }
    if (!filter(xp,Pp,D,b,R,rtk->nx,na)) {
        for (i=0;i<3;i++) std[i]=sqrt(Pp[i+i*rtk->nx]);
        trace(2,"%3d: %7.3f %9.3f (%9.3f/%9.3f) [%s]\n",na,norm(std,3),
              MIN(99999.999,s[1]/s[0]),s[0],s[1],buff);
    }
    free(xp); free(Pp);
}
/* decorrelate search space --------------------------------------------------*/
static int decorr_space(rtk_t *rtk, double *a, double *Q, double *D, int na,
                        const int *sat1, const int *sat2, const int *frq)
{
    double *W=mat(na,rtk->nx),*Z=eye(na);

    /* lambda reduction */
    if (lambda_reduction(na,Q,Z)) {
        free(W); free(Z);
        return 0;
    }
    /* a=Z'*a, Q=Z'*Q*Z, D'=Z'*D' */
    matmul("TN",na,1,na,1.0,Z,a,0.0,W);
    matcpy(a,W,na,1);
    matmul("TN",na,na,na,1.0,Z,Q,0.0,W);
    matmul("NN",na,na,na,1.0,W,Z,0.0,Q);
    matmul("NN",rtk->nx,na,na,1.0,D,Z,0.0,W);
    matcpy(D,W,rtk->nx,na);

    if (strstr(rtk->opt.pppopt,"-TRACE_AR")) {
        write_trace1(rtk,Z,a,Q,na,sat1,sat2,frq);
    }
    free(W); free(Z);
    return 1;
}
/* shrink search space -------------------------------------------------------*/
static int shrink_space(double *a, double *Q, double *H, int is, int na, int nx)
{
    int i,j,n=0,*index=imat(na,1);

    for (i=is;i<na;i++) {
        index[n++]=i;
    }
    for (i=0;i<n;i++) {
        a[i]=a[index[i]];
        for (j=0;j<n;j++) Q[j+i*n]=Q[index[j]+index[i]*na];
        matcpy(H+i*nx,H+index[i]*nx,nx,1);
    }
    free(index);
    return n;
}
/* estimated ambiguity combination ---------------------------------------------*/
static void ambiguity_LC(rtk_t *rtk, const obsd_t *obs, const int *exc, int n, const nav_t *nav,
                    const double *azel)
{
    const prcopt_t *opt = &rtk->opt;
    ambc_t *amb;
    double LC1,LC2,LC3,var1,var2,var3,sig,elmask,pb[NFREQ]={0};
    int i,j,sat,sys;

    trace(3,"ambiguity_LC: time=%s n=%d\n",time_str(obs[0].time,0),n);
    elmask = opt->elmaskar>0.0?opt->elmaskar:opt->elmin;

    for (i=0;i<n;i++) {
        sat=obs[i].sat;
        sys=satsys(sat,NULL);

        if (azel[1+2*i]<elmask||exc[i]) continue;

        for (j=0;j<NFREQ;j++) pb[j]=0.0;

        /* form ambiguity combination */
        if (sys & opt->arsys) {
            /* apply code bias corrections from CNES OSB file */
            for (j=0;j<NFREQ;j++) searchosb(obs[0].time,nav,obs[i].sat,sys,obs[i].code[j],NULL,pb+j);

            /* triple-freq carrier and code LC (cycle) */
            LC1 = nlane (rtk,obs+i,nav);
            LC2 = wlane (rtk,obs+i,nav);
            LC3 = ewlane(rtk,obs+i,nav);

            sig = sqrt(SQR(rtk->opt.err[1])+SQR(rtk->opt.err[2]/sin(azel[1+2*i])));
            amb = rtk->ambc+sat-1;

            if (rtk->ssat[sat-1].slip[0]||rtk->ssat[sat-1].slip[1]||
                rtk->ssat[sat-1].slip[2]||amb->n[0]==0.0||
                fabs(timediff(amb->epoch[0],obs[0].time))>MIN_ARC_GAP) {
                amb->n[0]=amb->n[1]=amb->n[2]=0;
                amb->LC[0]=amb->LC[1]=amb->LC[2]=0.0;
                amb->LCv[0]=amb->LCv[1]=amb->LCv[2]=0.0;
                amb->lam[0]=amb->lam[1]=amb->lam[2]=0.0;
                amb->fixcnt=0;
                for (j=0;j<MAXSAT;j++) amb->flags[j]=0;
            }

            /* narrowlane */
            if (LC1) {
                var1 = SQR(sig) / SQR(lam_LC(obs+i,nav,1,0,0));
                amb->n  [0]+=1;
                amb->LC [0]+=(LC1 -amb->LC [0])/amb->n[0];
                amb->LCv[0] = var1;
                amb->nl     =LC1-pb[0];
                amb->lam[0] =lam_LC(obs+i,nav,1,0,0);
                // amb->LCv[0]+=(var1-amb->LCv[0])/amb->n[0];
            }
            /* widelane */
            if (LC2) {
                var2 = var_LC(obs+i,nav,1,1,0,sig) / SQR(lam_LC(obs+i,nav,1,-1,0));
                amb->n[1]+=1;
                amb->LC [1]+=(LC2 -amb->LC [1])/amb->n[1];  /* average */
                amb->LCv[1] = var2;
                amb->wl=LC2-(pb[0]-pb[1]);
                amb->lam[1] =lam_LC(obs+i,nav,1,-1,0);
                // amb->LCv[1]+=(var2-amb->LCv[1])/amb->n[1];
            }
            /* extra widelane */
            if (LC3) {
                var3 = var_LC(obs+i,nav,0,1,1,sig) / SQR(lam_LC(obs+i,nav,0,1,-1));
                amb->n[2]+=1;
                amb->LC [2]+=(LC3 -amb->LC [2])/amb->n[2];  /* average */
                amb->LCv[2] = var3;
                amb->ewl=LC3-(pb[1]-pb[2]);
                amb->lam[2] =lam_LC(obs+i,nav,0,1,-1);
                // amb->LCv[2]+=(var3-amb->LCv[2])/amb->n[2];
            }
            amb->epoch[0]=obs[0].time;
        }
    }
}
/* fix solution ------------------------------------------------------------- */
static int fix_sol(rtk_t *rtk, double *sd, int n, const int *sat1, const int *sat2,
                      double *x, double *P, const double *lam, int frq1, int frq2)
{
    int i,j0,j1,k0,k1,info;
    double *v,*H,*R,*xp,*Pp;

    v=zeros(n,1); H=zeros(rtk->nx,n); R=zeros(n,n); xp=mat(rtk->nx,1);
    Pp=zeros(rtk->nx,rtk->nx);
    matcpy(xp,x,rtk->nx,1); matcpy(Pp,P,rtk->nx,rtk->nx);

    for (i=0;i<n;i++) {
        j0=IB(sat1[i],frq1,&rtk->opt); /* test sat: f0 */
        j1=IB(sat1[i],frq2,&rtk->opt); /* test sat: f1 */
        k0=IB(sat2[i],frq1,&rtk->opt); /* reference sat: f0 */
        k1=IB(sat2[i],frq2,&rtk->opt); /* reference sat: f1 */
        H[j0+i*rtk->nx]=-1.0;
        H[j1+i*rtk->nx]= 1.0;
        H[k0+i*rtk->nx]= 1.0;
        H[k1+i*rtk->nx]=-1.0;
        /* cycle->m */
        v[i]=(ROUND(sd[i])-sd[i])*lam[i];
        R[i+i*n]=SQR(CONST_AMB);
    }
    /* update states with constraints */
    if ((info=filter(xp,Pp,H,v,R,rtk->nx,n))) {
        trace(1,"filter error (info=%d)\n",info);
        free(v); free(H); free(R); free(xp);
        return 0;
    }
    matcpy(x,xp,rtk->nx,1);
    matcpy(P,Pp,rtk->nx,rtk->nx);
    free(v); free(H); free(R); free(xp);
    return 1;
}
/* fix extra wide-lane ambiguity -------------------------------------------- */
static int fix_amb_ewl(const gtime_t gtime, rtk_t *rtk, const nav_t *nav, int na, const int *sat1, const int *sat2, const int *frq,
                        double *x, double *P)
{
    /* sat1: test sat, sat2: reference sat */
    ambc_t *amb1,*amb2;
    double *sd_ewl,*var_ewl,*lam,frac;
    int i,sat,sys,newl=0,min_fix=4,stat=0,*sat1_ewl,*sat2_ewl;

    trace(3,"fix_amb_ewl: time=%s \n",time_str(gtime,0));

    sd_ewl=mat(na,1); var_ewl=mat(na,1); lam=mat(na,1);
    sat1_ewl=imat(na,1); sat2_ewl=imat(na,1);

    for (i=0;i<na;i++) {
        sat = sat1[i]; sat1_ewl[i]=0; sat2_ewl[i]=0;

        if (sat==sat2[i]||!(sys=satsys(sat,NULL))||frq[i]!=2) continue;
        amb1=rtk->ambc+sat1[i]-1;
        amb2=rtk->ambc+sat2[i]-1;

        if (amb1->lam[2]==0.0||amb1->ewl==0.0||amb2->ewl==0.0||
            amb1->LCv[2]==0.0||amb2->LCv[2]==0.0||amb2->n[2]<=rtk->opt.minlock) continue;

        /* single difference wide lane (cycle) and its variance (cycle^2) */
        sd_ewl[newl]  = amb2->ewl-amb1->ewl;
        var_ewl[newl] = amb2->LCv[2]+amb1->LCv[2];

        frac=fabs(ROUND(sd_ewl[newl])-sd_ewl[newl]);
        if (conffunc(ROUND(sd_ewl[newl]),sd_ewl[newl],SQRT(var_ewl[newl]))>=0.90&&
            frac<rtk->opt.thresar[2]) {
            sat1_ewl[newl]=sat;
            sat2_ewl[newl]=sat2[i];
            lam[newl]=amb1->lam[2];
            newl++;
        }
    }

    /* update states with integer ambiguity constraints */
    if (newl >= min_fix) {
        stat = fix_sol(rtk,sd_ewl,newl,sat1_ewl,sat2_ewl,x,P,lam,1,2);
    }
    free(sd_ewl); free(var_ewl); free(sat1_ewl); free(sat2_ewl); free(lam);
    return stat?newl:0;
}
/* fix wide-lane ambiguity -------------------------------------------------- */
static int fix_amb_wl(const gtime_t gtime, rtk_t *rtk, const nav_t *nav, int na, const int *sat1, const int *sat2, const int *frq,
                      int *sat1_wl, int *sat2_wl, double *x, double *P)
{
    /* sat1: test sat, sat2: reference sat */
    ambc_t *amb1,*amb2;
    double *sd_wl,*var_wl,*lam,frac;
    int i,sat,sys,nwl=0,min_fix=4,stat=0;

    trace(3,"fix_amb_wl: time=%s \n",time_str(gtime,0));

    sd_wl=mat(na,1); var_wl=mat(na,1); lam=mat(na,1);

    for (i=0;i<na;i++) {
        sat = sat1[i]; sat1_wl[i]=0; sat2_wl[i]=0; lam[i]=0.0;

        if (sat==sat2[i]||!(sys=satsys(sat,NULL))||frq[i]!=1) continue;
        amb1=rtk->ambc+sat1[i]-1;
        amb2=rtk->ambc+sat2[i]-1;

        if (amb1->lam[1]==0.0||amb1->wl==0.0||amb2->wl==0.0||
            amb1->LCv[1]==0.0||amb2->LCv[1]==0.0||amb2->n[1]<=rtk->opt.minlock) continue;

        /* single difference wide lane (cycle) and its variance (cycle^2) */
        sd_wl [nwl] = amb2->wl-amb1->wl;
        var_wl[nwl] = amb2->LCv[1]+amb1->LCv[1];

        frac=fabs(ROUND(sd_wl[nwl])-sd_wl[nwl]);
        if (conffunc(ROUND(sd_wl[nwl]),sd_wl[nwl],SQRT(var_wl[nwl]))>=0.90&&
            frac<rtk->opt.thresar[2]) {
            sat1_wl[nwl]=sat;
            sat2_wl[nwl]=sat2[i];
            lam[nwl]=amb1->lam[1];
            nwl++;
        }
    }

    /* update states with integer ambiguity constraints */
    if (nwl >= min_fix) {
        stat = fix_sol(rtk,sd_wl,nwl,sat1_wl,sat2_wl,x,P,lam,0,1);
    }
    free(sd_wl); free(var_wl); free(lam);
    return stat?nwl:0;
}
/* fix narrowlane ambiguity ------------------------------------------------- */
static int fix_amb_nl(const gtime_t gtime, rtk_t *rtk, const nav_t *nav, int na, const int *sat1, const int *sat2,
                        double *x, double *P)
{
    /* sat1: test sat, sat2: reference sat */
    ambc_t *amb1,*amb2;
    int i,j,k,m=0,n=0,l,min_fix=4,*sat1_n1,*sat2_n1,info,stat=0,trace_AR=0,frq[MAXOBS*NFREQ*2];

    const double thres_fact[]={3.0,2.5,2.0,1.5,1.2};
    double thres=0.33,sig,s[2],N[MAXOBS*NFREQ*2],*sd_n1,*lam,*H,*E,*Q,*F,*P1,*R;

    trace(3,"fix_amb_nl: time=%s \n",time_str(gtime,0));

    sd_n1=mat(na,1); lam=mat(na,1); H=zeros(rtk->nx,na);
    sat1_n1=imat(na,1); sat2_n1=imat(na,1);
    if (strstr(rtk->opt.pppopt,"-TRACE_AR")) trace_AR=1;

    /* check validity and construct projection matrix */
    for (i=0;i<na;i++) {
        j=IB(sat1[i],0,&rtk->opt); /* test sat, N1 */
        k=IB(sat2[i],0,&rtk->opt); /* reference sat, N1 */
        amb1=rtk->ambc+sat1[i]-1;
        amb2=rtk->ambc+sat2[i]-1;
        if (amb1->lam[0]==0.0||amb1->nl==0.0||amb2->nl==0.0||
            amb1->LCv[0]==0.0||amb2->LCv[0]==0.0||amb2->n[0]<=rtk->opt.minlock) continue;
        sat1_n1[m] = sat1[i];
        sat2_n1[m] = sat2[i];
        sd_n1  [m] = amb2->nl-amb1->nl;
        lam    [m] = amb1->lam[0];
        H[j+m*rtk->nx]=-1.0 / lam[m];
        H[k+m*rtk->nx]= 1.0 / lam[m];
        m++;
    }
    if (m<min_fix) {
        free(sd_n1); free(lam); free(H); free(sat1_n1); free(sat2_n1);
        return stat;
    }

    /* covariance of N1 ambiguities (cycle^2) */
    E=zeros(m,rtk->nx); Q=zeros(m,m);
    matmul("TN",m,rtk->nx,rtk->nx,1.0,H,P,0.0,E);
    matmul("NN",m,m,rtk->nx,1.0,E,H,0.0,Q);

    /* keep symmetry of covariance matrix */
    for (i=0;i<m;i++) for (j=0;j<i;j++) {
        Q[i+j*m]=Q[j+i*m]=(Q[i+j*m]+Q[j+i*m])*0.5;
    }

    /* success rate test */
    for (i=0;i<m;i++) {
        j=IB(sat1_n1[i],0,&rtk->opt); /* test sat, N1 */
        k=IB(sat2_n1[i],0,&rtk->opt); /* reference sat, N1 */
        sig = SQRT(Q[i+i*m]);
        if (conffunc(ROUND(sd_n1[i]),sd_n1[i],sig)>=0.90) {
            sat1_n1[n]=sat1_n1[i];
            sat2_n1[n]=sat2_n1[i];
            amb1=rtk->ambc+sat1_n1[n]-1;
            lam[n] = amb1->lam[0];
            frq[n] = 0;
            sd_n1[n] = sd_n1[i];
            for (l=0;l<rtk->nx;l++) H[l+n*rtk->nx]=0.0;
            H[j+n*rtk->nx]=-1.0 / lam[n];
            H[k+n*rtk->nx]= 1.0 / lam[n];
            n++;
        }
    }

    if (n<min_fix) {
        free(sd_n1); free(lam); free(H); free(sat1_n1); free(sat2_n1);
        free(E); free(Q);
        return stat;
    }

    /* covariance of successful N1 ambiguities */
    F=zeros(n,rtk->nx); P1=zeros(n,n);
    matmul("TN",n,rtk->nx,rtk->nx,1.0,H,P,0.0,F);
    matmul("NN",n,n,rtk->nx,1.0,F,H,0.0,P1);

    /* keep symmetry of covariance matrix */
    for (i=0;i<n;i++) for (j=0;j<i;j++) {
        P1[i+j*n]=P1[j+i*n]=(P1[i+j*n]+P1[j+i*n])*0.5;
    }

    /* decorrelation space with Z-transform */
    if (!decorr_space(rtk,sd_n1,P1,H,n,sat1_n1,sat2_n1,frq)) goto exit;

    /* LAMBDA search with partial ambiguity resolution */
    for (i=0;i<rtk->opt.armaxiter&&n>=MIN_AMB_RES;i++) {
        /* integer least-square (a->N) */
        if (lambda_search(n,2,sd_n1,P1,N,s)||s[0]<=0.0) {
            goto exit;
        }
        if (trace_AR) {
            write_trace2(rtk,x,P1,sd_n1,N,H,n,s);
        }
        thres=rtk->opt.thresar[0];
        // if (n-MIN_AMB_RES<5) thres*=thres_fact[n-MIN_AMB_RES];

        /* validation by ratio-test */
        if (s[1]/s[0]>=thres) break;

        /* shrink search space, remove first element */
        n=shrink_space(sd_n1,Q,H,1,n,rtk->nx);
    }
    rtk->sol.ratio=(float)MIN(s[1]/s[0],999.9);
    rtk->sol.thres=(float)thres;

    if (i>=rtk->opt.armaxiter||n<MIN_AMB_RES) goto exit;

    /* update fix flags */
    stat = 1;
    for (i=0;i<n;i++) {
        rtk->ssat[sat1_n1[i]-1].fix[frq[i]]=rtk->ssat[sat2_n1[i]-1].fix[frq[i]]=2;
    }

    /* update states with integer ambiguity constraints */
    R=zeros(n,n);
    for (i=0;i<n;i++) {
        sd_n1[i]=(N[i]-sd_n1[i])*lam[i];
        R[i+i*n]=SQR(CONST_AMB);
    }
    if ((info=filter(x,P,H,sd_n1,R,rtk->nx,n))) {
        trace(1,"filter error (info=%d)\n",info);
    }
    free(R);

    exit:
    free(sd_n1); free(lam); free(H); free(sat1_n1); free(sat2_n1);
    free(E); free(Q); free(F); free(P1);
    return stat;
}
/* ambiguity resolution in ppp -----------------------------------------------*/
extern int ppp_ar_dev(rtk_t *rtk, const obsd_t *obs, int n, int *exc,
                    const nav_t *nav, const double *azel, double *x, double *P)
{
    if (n<=0||rtk->opt.modear<ARMODE_CONT) return 0;

    int i,j,m=0,stat=0,*NW,nwl=0,newl=0,na=0,sat1[MAXOBS*NFREQ],sat2[MAXOBS*NFREQ],frq[MAXOBS*NFREQ];
    int *sat1_wl,*sat2_wl;
    if (rtk->opt.ionoopt!=IONOOPT_EST||rtk->opt.nf<2) return 0;

    trace(3,"pppamb: time=%s n=%d\n",time_str(obs[0].time,0),n);

    /* ambiguity combination */
    ambiguity_LC(rtk,obs,exc,n,nav,azel); /* narrowlane, LC1, widelane, LC2, extra widelane, LC3 */

    /* generate satellite SD */
    for (i=0;i<rtk->opt.nf;i++) {
        if (rtk->opt.freqopt==1&&i==1) continue;
        na+=gen_sat_sd(rtk,obs,n,exc,azel,i,sat1+na,sat2+na,frq+na);
    }
    if (na<=0) return 0;

    sat1_wl=imat(na,1); sat2_wl=imat(na,1);

    /* fix extra widelane ambiguity (optional) */
    newl = fix_amb_ewl(obs[0].time,rtk,nav,na,sat1,sat2,frq,x,P);

    /* fix wide-lane ambiguity */
    nwl = fix_amb_wl(obs[0].time,rtk,nav,na,sat1,sat2,frq,sat1_wl,sat2_wl,x,P);

    /* fix narrowlane ambiguity */
    /* TODO: factorization error */
    if (nwl) {
        stat = fix_amb_nl(obs[0].time,rtk,nav,nwl,sat1_wl,sat2_wl,x,P);
    }

#if 0
    /* ambiguity resolution by WL/NL for iono-free LC */
    if (rtk->opt.ionoopt==IONOOPT_IFLC) {
        return ppp_amb_IFLC(rtk,obs,n,exc,nav,azel,x,P);
    }
    /* ambiguity resolution by ILS */
    else {
        return ppp_amb_ILS(rtk,obs,n,exc,nav,azel,x,P);
    }
#endif
    free(sat1_wl); free(sat2_wl);

    return stat?nwl:0;
}