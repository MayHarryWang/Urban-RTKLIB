/*------------------------------------------------------------------------------
* ppp_ar.c : ppp ambiguity resolution
*
* reference :
*    [1] H.Okumura, C-gengo niyoru saishin algorithm jiten (in Japanese),
*        Software Technology, 1991
*
*          Copyright (C) 2012-2015 by T.TAKASU, All rights reserved.
*
* version : $Revision:$ $Date:$
* history : 2013/03/11  1.0  new
*           2015/05/15  1.1  refine complete algorithms
*           2015/05/31  1.2  delete WL-ambiguity resolution by ILS
*                            add PAR (partial ambiguity resolution)
*           2015/11/26  1.3  support option opt->pppopt=-TRACE_AR
*           2024/02/01  1.4  port from previous version of MALIB
*                            support option opt->arsys in gen_sat_sd()
*-----------------------------------------------------------------------------*/
#include "../include/rtklib.h"
#include <assert.h>

#if 0
static const char rcsid[]="$Id:$";
#endif

#define MIN_AMB_RES 4         /* min number of ambiguities for ILS-AR */
#define MIN_ARC_GAP 300.0     /* min arc gap (s) */
#define CONST_AMB   0.01     /* constraint to fixed ambiguity */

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
#define NX(opt)     (NR(opt)+NB(opt))
#define IV(opt)     3
#define IC(s,opt)   (NP(opt)+(s))
#define ICd(opt)    (NP(opt)+NC(opt)) /* Clock drift */
#define IT(opt)     (NP(opt)+NC(opt)+NCd(opt))
#define II(s,opt)   (NP(opt)+NC(opt)+NT(opt)+NCd(opt)+(s)-1)
#define ID(opt)     (NP(opt)+NC(opt)+NT(opt)+NI(opt)+NCd(opt))
#define IB(s,f,opt) (NR(opt)+MAXSAT*(f)+(s)-1)

#if 0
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
static double conf_func(int N, double B, double var)
{
    double x,p=1.0,sig=sqrt(var);
    int i;

    x=fabs(B-N);
    for (i=1;i<6;i++) {
        p-=f_erfc((i-x)/(SQRT2*sig))-f_erfc((i+x)/(SQRT2*sig));
    }
    return p;
}
#endif
// /* wave length of LC (m) -----------------------------------------------------*/
// static double lam_LC(int i, int j, int k, int sys)
// {
//     double f1=FREQL1,f2=FREQL2,f5=FREQL5;
//     switch(sys) {
//         case SYS_GPS: f1=FREQL1,f2=FREQL2,f5=FREQL5; break;
//         case SYS_QZS: f1=FREQL1,f2=FREQL2,f5=FREQL5; break;
//         case SYS_GAL: f1=FREQL1,f2=FREQE5b,f5=FREQL5; break;
//         case SYS_CMP: f1=FREQ1_CMP,f2=FREQ2_CMP,f5=FREQ3_CMP; break;
//     }
//     return CLIGHT/(i*f1+j*f2+k*f5);
// }
// /* Wide lane (cycle) ---------------------------------------------------------*/
// static double wlane(rtk_t *rtk, const obsd_t *obs, const nav_t *nav)
// {
//     double frq1,frq2;
//     int ix1,ix2;
//     frq1 = sat2freq(obs->sat,obs->code[0],nav);
//     frq2 = sat2freq(obs->sat,obs->code[1],nav);
//     ix1  = IB(obs->sat,0,&rtk->opt);
//     ix2  = IB(obs->sat,1,&rtk->opt);
//     if (frq1==0.0||frq2==0.0||rtk->x[ix1]==0.0||rtk->x[ix2]==0.0) {
//         return 0.0;
//     }
//     /* return N_WL=N2-N1 */
//     return (rtk->x[ix2]*frq2-rtk->x[ix1]*frq1)/CLIGHT;
// }
// /* Extra Wide lane (cycle) ---------------------------------------------------------*/
// static double ewlane(rtk_t *rtk, const obsd_t *obs, const nav_t *nav)
// {
//     double frq1,frq2;
//     int ix1,ix2;
//     frq1 = sat2freq(obs->sat,obs->code[1],nav);
//     frq2 = sat2freq(obs->sat,obs->code[2],nav);
//     ix1  = IB(obs->sat,1,&rtk->opt);
//     ix2  = IB(obs->sat,2,&rtk->opt);
//     if (frq1==0.0||frq2==0.0||rtk->x[ix1]==0.0||rtk->x[ix2]==0.0) {
//         return 0.0;
//     }
//     /* return N_WL=N3-N2 */
//     return (rtk->x[ix2]*frq2-rtk->x[ix1]*frq1)/CLIGHT;
// }
// /* carrier-phase LC (m) ------------------------------------------------------*/
// static double L_LC(int i, int j, int k, const double *L)
// {
//     const double f1=FREQL1,f2=FREQL2,f5=FREQL5;
//     double L1,L2,L5;
//
//     if ((i&&!L[0])||(j&&!L[1])||(k&&!L[2])) {
//         return 0.0;
//     }
//     L1=CLIGHT/f1*L[0];
//     L2=CLIGHT/f2*L[1];
//     L5=CLIGHT/f5*L[2];
//     return (i*f1*L1+j*f2*L2+k*f5*L5)/(i*f1+j*f2+k*f5);
// }
// /* pseudorange LC (m) --------------------------------------------------------*/
// static double P_LC(int i, int j, int k, const double *P)
// {
//     const double f1=FREQL1,f2=FREQL2,f5=FREQL5;
//     double P1,P2,P5;
//
//     if ((i&&!P[0])||(j&&!P[1])||(k&&!P[2])) {
//         return 0.0;
//     }
//     P1=P[0];
//     P2=P[1];
//     P5=P[2];
//     return (i*f1*P1+j*f2*P2+k*f5*P5)/(i*f1+j*f2+k*f5);
// }
// /* noise variance of LC (m) --------------------------------------------------*/
// static double var_LC(int i, int j, int k, double sig)
// {
//     const double f1=FREQL1,f2=FREQL2,f5=FREQL5;
//
//     return (SQR(i*f1)+SQR(j*f2)+SQR(k*f5))/SQR(i*f1+j*f2+k*f5)*SQR(sig);
// }
/*  The F inverse distribution function */
static const double qf[6][60] = {
 /* significance level, alpha=0.001(0.1%) */
    {405284.07,999.00,141.11,53.44,29.75,20.03,15.02,12.05,10.11,8.75,
     7.76,7.00,6.41,5.93,5.54,5.20,4.92,4.68,4.47,4.29,
     4.13,3.98,3.85,3.74,3.63,3.53,3.44,3.36,3.29,3.22,
     3.15,3.09,3.04,2.98,2.93,2.89,2.84,2.80,2.76,2.73,
     2.69,2.66,2.63,2.60,2.57,2.54,2.51,2.49,2.46,2.44,
     2.42,2.40,2.38,2.36,2.34,2.32,2.30,2.28,2.27,2.25},
 /* significance level, alpha=0.005(0.5%) */
    {16210.72,199.00,47.47,23.15,14.94,11.07,8.89,7.50,6.54,5.85,
    5.32,4.91,4.57,4.30,4.07,3.87,3.71,3.56,3.43,3.32,
    3.22,3.12,3.04,2.97,2.90,2.84,2.78,2.72,2.67,2.63,
    2.58,2.54,2.51,2.47,2.44,2.41,2.38,2.35,2.32,2.30,
    2.27,2.25,2.23,2.21,2.19,2.17,2.15,2.13,2.11,2.10,
    2.08,2.07,2.05,2.04,2.02,2.01,2.00,1.99,1.97,1.96},
 /* significance level, alpha=0.010(1.0%) */
    {4052.18,99.00,29.46,15.98,10.97,8.47,6.99,6.03,5.35,4.85,
    4.46,4.16,3.91,3.70,3.52,3.37,3.24,3.13,3.03,2.94,
    2.86,2.78,2.72,2.66,2.60,2.55,2.51,2.46,2.42,2.39,
    2.35,2.32,2.29,2.26,2.23,2.21,2.18,2.16,2.14,2.11,
    2.09,2.08,2.06,2.04,2.02,2.01,1.99,1.98,1.96,1.95,
    1.94,1.92,1.91,1.90,1.89,1.88,1.87,1.86,1.85,1.84},
 /* significance level, alpha=0.050(5.0%) */
    {161.45,19.00,9.28,6.39,5.05,4.28,3.79,3.44,3.18,2.98,
     2.82,2.69,2.58,2.48,2.40,2.33,2.27,2.22,2.17,2.12,
     2.08,2.05,2.01,1.98,1.96,1.93,1.90,1.88,1.86,1.84,
     1.82,1.80,1.79,1.77,1.76,1.74,1.73,1.72,1.70,1.69,
     1.68,1.67,1.66,1.65,1.64,1.63,1.62,1.62,1.61,1.60,
     1.59,1.58,1.58,1.57,1.56,1.56,1.55,1.55,1.54,1.53},
 /* significance level, alpha=0.100(10.0%) */
    {39.86,9.00,5.39,4.11,3.45,3.05,2.78,2.59,2.44,2.32,
    2.23,2.15,2.08,2.02,1.97,1.93,1.89,1.85,1.82,1.79,
    1.77,1.74,1.72,1.70,1.68,1.67,1.65,1.63,1.62,1.61,
    1.59,1.58,1.57,1.56,1.55,1.54,1.53,1.52,1.51,1.51,
    1.50,1.49,1.48,1.48,1.47,1.46,1.46,1.45,1.45,1.44,
    1.44,1.43,1.43,1.42,1.42,1.41,1.41,1.40,1.40,1.40},
 /* significance level, alpha=0.200(20.0%) */
    {9.47,4.00,2.94,2.48,2.23,2.06,1.94,1.86,1.79,1.73,
    1.69,1.65,1.61,1.58,1.56,1.54,1.52,1.50,1.48,1.47,
    1.45,1.44,1.43,1.42,1.41,1.40,1.39,1.38,1.37,1.36,
    1.36,1.35,1.34,1.34,1.33,1.33,1.32,1.32,1.31,1.31,
    1.30,1.30,1.30,1.29,1.29,1.28,1.28,1.28,1.27,1.27,
    1.27,1.26,1.26,1.26,1.26,1.25,1.25,1.25,1.25,1.24}
};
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
/* average LC ----------------------------------------------------------------*/
static void average_LC(rtk_t *rtk, const obsd_t *obs, const int *exc, int n, const nav_t *nav,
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
            // for (j=0;j<NFREQ;j++) searchosb(obs[0].time,nav,obs[i].sat,sys,obs[i].code[j],NULL,pb+j);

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
/* generate satellite SD (single-difference) ---------------------------------*/
static int gen_sat_sd(rtk_t *rtk, const obsd_t *obs, int n, const int *exc,
                      const double *azel, int f, int *sat1, int *sat2, int *frq)
{
    static int sat_ref[5][NFREQ]={{0}}; /* reference satellite for each frequency */
    int sys[5],s=0;
    double elmask,elhold,el[MAXOBS];
    int i,j,k,m,ns=0,sat[MAXOBS];

    if (rtk->opt.arsys & SYS_GPS) sys[s++]=SYS_GPS;
    if (rtk->opt.arsys & SYS_GAL) sys[s++]=SYS_GAL;
    if (rtk->opt.arsys & SYS_QZS) sys[s++]=SYS_QZS;
    if (rtk->opt.arsys & SYS_CMP) sys[s++]=SYS_CMP;
    sys[s]=0;

    elmask=MAX(rtk->opt.elmaskar,rtk->opt.elmin);
    elhold=rtk->opt.elmaskhold;

    for (i=0;sys[i];i++) { /* for each system */

        /* sort by elevation angle */
        for (j=m=0;j<n;j++) {
            if (exc[j]||!(satsys(obs[j].sat,NULL)&sys[i])||rtk->ssat[obs[j].sat-1].slip[f]||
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
        /* hold reference satellite if the elevation angle > elmaskhold */
        if (sat_ref[sys[i]][f]!=0 && sat_ref[sys[i]][f]!=sat[0]) {
            for (j=0;j<m;j++) {
                if (sat[j]==sat_ref[sys[i]][f] && el[j]>elhold) {
                    SWAP_I(sat[j],sat[0]);
                    break;
                }
            }
        }
        /* generate SD referenced to max elevation angle */
        for (j=1;j<m;j++) {
            sat1[ns]=sat[j];
            sat2[ns]=sat[0];
            frq[ns++]=f;
        }
        sat_ref[sys[i]][f]=sat[0]; /* reference satellite for each frequency and constellation */
    }
    return ns; /* # of SD */
}
#if 0
/* filter EWL-ambiguity ------------------------------------------------------*/
static void filter_EWL(rtk_t *rtk, const obsd_t *obs, int n, const int *exc,
                       const nav_t *nav, const double *azel)
{
    const double *lam;
    ambc_t *amb;
    double lamE,lamN,EW,var,K;
    int i,sat,sys;

    for (i=0;i<n;i++) {
        sat=obs[i].sat;
        sys=satsys(sat,NULL);
        if (sys!=SYS_GPS&&sys!=SYS_QZS) continue;
        amb=rtk->ambc+sat-1;
        lam=nav->lam[sat-1];

        if (rtk->ssat[sat-1].slip[1]||rtk->ssat[sat-1].slip[2]||
            fabs(timediff(amb->epoch[0],obs[i].time))>MIN_ARC_GAP) {
            amb->n[1]=0;
        }
        if (exc[i]||azel[1+2*i]<rtk->opt.elmin||lam[1]==0.0||lam[2]==0.0||
            obs[i].L[1]==0.0||obs[i].P[2]==0.0||
            obs[i].L[1]==0.0||obs[i].P[2]==0.0) continue;

        /* EMW-LC and variance */
        lamE=lam[1]*lam[2]/(lam[2]-lam[1]);
        lamN=lam[1]*lam[2]/(lam[2]+lam[1]);
        EW=lamE*(obs[i].L[1]-obs[i].L[2])-
           lamN*(obs[i].P[1]/lam[1]+obs[i].P[2]/lam[2]);
        var=SQR(0.7*rtk->opt.eratio[0])*
            (SQR(rtk->opt.err[1])+SQR(rtk->opt.err[2]/sin(azel[1+2*i])));

        /* filter EWL-ambiguity */
        if (amb->n[1]<=0) {
            amb->LC[1]=EW;
            amb->LCv[1]=SQR(10.0);
            amb->n[1]=1;
            amb->epoch[1]=obs[i].time;
        }
        else if (SQR(EW-amb->LC[1])<=amb->LCv[1]*25.0) {
            K=amb->LCv[1]/(amb->LCv[1]+var);
            amb->LC[1]+=K*(EW-amb->LC[1]);
            amb->LCv[1]-=K*amb->LCv[1];
            amb->n[1]++;
            amb->epoch[1]=obs[i].time;
        }
    }
}
/* filter WL-ambiguity -------------------------------------------------------*/
static void filter_WL(rtk_t *rtk, const obsd_t *obs, int n, const int *exc,
                      const nav_t *nav, const double *azel)
{
    const double *lam;
    ambc_t *amb;
    double lamW,lamN,MW,var,K;
    int i,l,sat;

    for (i=0;i<n;i++) {
        sat=obs[i].sat;
        amb=rtk->ambc+sat-1;
        lam=nav->lam[sat-1];
        l=satsys(sat,NULL)==SYS_GAL?2:1; /* L1/L2 or L1/L5 */

        if (rtk->ssat[sat-1].slip[0]||rtk->ssat[sat-1].slip[l]||
            fabs(timediff(amb->epoch[0],obs[i].time))>MIN_ARC_GAP) {
            amb->n[0]=0;
        }
        if (exc[i]||azel[1+2*i]<rtk->opt.elmin||lam[0]==0.0||lam[l]==0.0||
            obs[i].L[0]==0.0||obs[i].P[0]==0.0||
            obs[i].L[l]==0.0||obs[i].P[l]==0.0) continue;

        /* MW-LC and variance */
        lamW=lam[0]*lam[l]/(lam[l]-lam[0]);
        lamN=lam[0]*lam[l]/(lam[l]+lam[0]);
        MW=lamW*(obs[i].L[0]-obs[i].L[l])-
           lamN*(obs[i].P[0]/lam[0]+obs[i].P[l]/lam[l]);
        var=SQR(0.7*rtk->opt.eratio[0])*
            (SQR(rtk->opt.err[1])+SQR(rtk->opt.err[2]/sin(azel[1+2*i])));

        /* filter WL-ambiguity */
        if (amb->n[0]<=0) {
            amb->LC[0]=MW;
            amb->LCv[0]=SQR(10.0);
            amb->n[0]=1;
            amb->epoch[0]=obs[i].time;
        }
        else if (SQR(MW-amb->LC[0])<=amb->LCv[0]*25.0) {
            K=amb->LCv[0]/(amb->LCv[0]+var);
            amb->LC[0]+=K*(MW-amb->LC[0]);
            amb->LCv[0]-=K*amb->LCv[0];
            amb->n[0]++;
            amb->epoch[0]=obs[i].time;
        }
    }
}
/* ambiguity resolution by WL/NL for iono-free LC ----------------------------*/
static int ppp_amb_IFLC(rtk_t *rtk, const obsd_t *obs, int n, int *exc,
                        const nav_t *nav, const double *azel, double *x,
                        double *P)
{
    const double *lam;
    ambc_t *amb1,*amb2;
    double lamN,lamW,lamE,C1,C2,Be,Bw,B1,varw,var1;
    double v[MAXOBS],R[MAXOBS*MAXOBS]={0},*H,*thres=rtk->opt.thresar;
    int i,j,k,l,info,ns,nw=0,na=0,Ne,Nw,N1,sat1[MAXOBS],sat2[MAXOBS],frq[MAXOBS];

    /* filter EWL-ambiguity */
    filter_EWL(rtk,obs,n,exc,nav,azel);

    /* filter WL-ambiguity */
    filter_WL(rtk,obs,n,exc,nav,azel);

    /* generate satellite SD */
    if (!(ns=gen_sat_sd(rtk,obs,n,exc,azel,0,sat1,sat2,frq))) return 0;

    H=zeros(rtk->nx,ns);

    for (i=0;i<ns;i++) {
        lam=nav->lam[sat1[i]-1];
        l=satsys(sat1[i],NULL)==SYS_GAL?2:1; /* L1/L2 or L1/L5 */
        lamE=lam[1]*lam[2]/(lam[2]-lam[1]);
        lamW=lam[0]*lam[l]/(lam[l]-lam[0]);
        lamN=lam[0]*lam[l]/(lam[l]+lam[0]);
        C1= SQR(lam[l])/(SQR(lam[l])-SQR(lam[0]));
        C2=-SQR(lam[0])/(SQR(lam[l])-SQR(lam[0]));

        j=IB(sat1[i],0,&rtk->opt);
        k=IB(sat2[i],0,&rtk->opt);
        amb1=rtk->ambc+sat1[i]-1;
        amb2=rtk->ambc+sat2[i]-1;
        if (!amb1->n[0]||!amb2->n[0]) continue;

        if (amb1->n[1]&&amb2->n[1]) {
            Be=(amb1->LC[1]-amb2->LC[1])/lamE;
            Ne=ROUND(Be);
#if 0
            trace(2,"%s sat=%2d-%2d:Be=%13.4f Fe=%7.4f\n",time_str(obs[0].time,0),
                  sat1[i],sat2[i],Be,Be-Ne);
#endif
        }
        /* round WL- and L1-ambiguity */
        Bw=(amb1->LC[0]-amb2->LC[0])/lamW;
        Bw+=nav->wlbias[sat1[i]-1]-nav->wlbias[sat2[i]-1]; /* correct WL-bias */
        Nw=ROUND(Bw);
        B1=(x[j]-x[k]+C2*lam[l]*Nw)/lamN;
        N1=ROUND(B1);
        varw=(amb1->LCv[0]+amb2->LCv[0])/SQR(lamW);
        var1=(P[j+j*rtk->nx]+P[k+k*rtk->nx]-2.0*P[j+k*rtk->nx])/SQR(lamN);

        if (conf_func(Nw,Bw,varw)<thres[1]||fabs(Nw-Bw)>thres[2]) continue;
        nw++;
        if (conf_func(N1,B1,var1)<thres[1]||fabs(N1-B1)>thres[3]) continue;

        /* constraint to fixed LC-ambiguty */
        H[j+na*rtk->nx]= 1.0;
        H[k+na*rtk->nx]=-1.0;
        v[na++]=C1*lam[0]*N1+C2*lam[l]*(N1-Nw)-(rtk->x[j]-rtk->x[k]);

        /* update fix flags */
        rtk->ssat[sat1[i]-1].fix[0]=rtk->ssat[sat2[i]-1].fix[0]=2;
    }
    rtk->sol.age  =(float)nw; /* # of WL-fixed */
    rtk->sol.ratio=(float)na; /* # of NL-fixed */

    if (na<=0) {
        free(H);
        return 0;
    }
    for (i=0;i<na;i++) R[i+i*na]=SQR(CONST_AMB);

    /* update states with fixed LC-ambiguity constraints */
    if ((info=filter(x,P,H,v,R,rtk->nx,na))) {
        trace(1,"filter error (info=%d)\n",info);
        free(H);
        return 0;
    }
    free(H);
    return 1;
}
#endif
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
/* freq-ambiguity resolution by ILS ------------------------------------------*/
static int ppp_amb_ILS_FRQ_dev(rtk_t *rtk, const obsd_t *obs, int n, const int *exc,
                           const nav_t *nav, const double *azel,
                           const double *x, const double *P, double *D,
                           double *a, double *N)
{
#if 0
    const double *lam,thres_fact[]={3.0,2.5,2.0,1.5,1.2};
#else
    const double thres_fact[]={3.0,2.5,2.0,1.5,1.2};
#endif
    /* sat1: test sat, sat2: reference sat */
    ambc_t *amb1,*amb2;
    double *W,*Q,s[2],thres=0.0,frac,sig;
    int i,j,k,f,l,j0,k0,j1,k1,na=0,nb[NFREQ]={0},nv=0;
    int index[MAXOBS*NFREQ]={0},sat1[MAXOBS*NFREQ],sat2[MAXOBS*NFREQ],frq[MAXOBS*NFREQ];
    int trace_AR=0;

    if (strstr(rtk->opt.pppopt,"-TRACE_AR")) trace_AR=1;

    /* generate satellite SD */
    for (i=0;i<rtk->opt.nf;i++) {
        if (rtk->opt.freqopt==1&&i==1) continue;
        na+=gen_sat_sd(rtk,obs,n,exc,azel,i,sat1+na,sat2+na,frq+na);
    }
    if (na<=0) return 0;

    /* freq-ambiguity SD-matrix */
    for (f=0;f<rtk->opt.nf;f++) {
        /* f=0: narrowlane,
         * f=1: widelane,
         * f=2: extra wide lane
         */
        nb[f]=0;
        for (i=0;i<na;i++) {
            if (frq[i]!=f) continue;
            for(l=0;l<n;l++)if(sat1[i]==obs[l].sat)break;
            amb1=rtk->ambc+sat1[i]-1; /* test */
            amb2=rtk->ambc+sat2[i]-1; /* reference */
            if (amb1->LC[f]==0.0||amb2->LC[f]==0.0) continue;
            if (f>0&&(amb1->LC[f-1]==0.0||amb2->LC[f-1]==0.0)) continue;
            j0=IB(sat1[i],frq[i],&rtk->opt); /* test */
            k0=IB(sat2[i],frq[i],&rtk->opt); /* reference */
            D[j0+nv*rtk->nx]= 1.0/(CLIGHT/sat2freq(obs[l].sat,obs[l].code[frq[i]],nav));
            D[k0+nv*rtk->nx]=-1.0/(CLIGHT/sat2freq(obs[l].sat,obs[l].code[frq[i]],nav));
            if (f>0) {
                j1=IB(sat1[i],frq[i]-1,&rtk->opt); /* test */
                k1=IB(sat2[i],frq[i]-1,&rtk->opt); /* reference */
                D[j1+nv*rtk->nx]=-1.0/(CLIGHT/sat2freq(obs[l].sat,obs[l].code[frq[i]-1],nav));
                D[k1+nv*rtk->nx]= 1.0/(CLIGHT/sat2freq(obs[l].sat,obs[l].code[frq[i]-1],nav));
            }
            nv++;
            nb[f]++;
        }
    }
    W=mat(rtk->nx,nv); Q=mat(nv,nv);
    matmul("TN",nv,1,rtk->nx,1.0,D,x,0.0,a);
    matmul("TN",nv,rtk->nx,rtk->nx,1.0,D,P,0.0,W);
    matmul("NN",nv,nv,rtk->nx,1.0,W,D,0.0,Q);

    /* Rounding widelane and extra widelane */
    for (i=nv-1,j=0;i>=nb[0];i--) {
        frac=fabs(ROUND(a[i])-a[i]);
        sig=SQRT(Q[i+i*nv]);
        if (conffunc(ROUND(a[i]),a[i],sig)>=0.99&&
            frac<rtk->opt.thresar[2]) {
            index[j]=i;
            j++;
        }
    }

    /* decorrelate search space */
    if (!decorr_space(rtk,a,Q,D,na,sat1,sat2,frq)) {
        free(W); free(Q);
        return 0;
    }
    for (i=0;i<rtk->opt.armaxiter&&na>=MIN_AMB_RES;i++) {

        /* integer least-square (a->N) */
        if (lambda_search(na,2,a,Q,N,s)||s[0]<=0.0) {
            free(W); free(Q);
            return 0;
        }
        if (trace_AR) {
            write_trace2(rtk,x,P,a,N,D,na,s);
        }
        thres=rtk->opt.thresar[0];
        // if (na-MIN_AMB_RES<5) thres*=thres_fact[na-MIN_AMB_RES];

        /* validation by ratio-test */
        if (s[1]/s[0]>=thres) break;

        /* shrink search space */
        na=shrink_space(a,Q,D,1,na,rtk->nx);
    }
    free(W); free(Q);

    rtk->sol.ratio=(float)MIN(s[1]/s[0],999.9);
    rtk->sol.thres=(float)thres;

    if (i>=rtk->opt.armaxiter||na<MIN_AMB_RES) return 0;

    /* update fix flags */
    for (i=0;i<na;i++) {
        rtk->ssat[sat1[i]-1].fix[frq[i]]=rtk->ssat[sat2[i]-1].fix[frq[i]]=2;
    }
    return na;
}
/* update fixed solution and covariance --------------------------------------*/
static void update_sol(rtk_t *rtk, double *x, double *P, const int nb, const int *sat_list, const int *sys_list,
                        const double *dx, const double *Pa)
{
    const prcopt_t *opt=&rtk->opt;
    int i,j,k,sys,nv=0;
    /* Position */
    for (i=0;i<3;i++) {
        x[i]-=dx[nv];
        for (j=0;j<3;j++) {
            P[i+j*rtk->nx]=Pa[i+j*nb];
        }
        nv++;
    }
    /* Clock */
    for (i=0;i<NSYS;i++) {
        if (sys_list[i]<0) continue;
        sys=sys_list[i];
        switch (sys) {
            case SYS_GLO: k=1; break;
            case SYS_GAL: k=2; break;
            case SYS_CMP: k=3; break;
            case SYS_IRN: k=4; break;
            default:      k=0; break;
        }
        x[IC(k,opt)]-=dx[nv];
        /* TODO: Covariance */
        nv++;
    }
    /* Troposphere */
    for (i=0;i<NT(opt);i++) {
        x[IT(opt)]-=dx[nv];
        /* TODO: Covariance */
        nv++;
    }
    /* Ionosphere */
    for (i=0;i<MAXSAT;i++) {
        if (sat_list[i]==0) continue;
        /* TODO: Covariance */
        x[II(sat_list[i],opt)]-=dx[nv];
        nv++;
    }
}
/* assign transformation matrix ----------------------------------------------*/
static int transformation(rtk_t *rtk, const int *sat_list, const int *sys_list, double *W)
{
    const prcopt_t *opt=&rtk->opt;
    int i,k,nv=0,sys;
    for (i=0;i<3;i++) {
        W[i+nv*rtk->nx]=1.0;                    /* Position */
        nv++;
    }
    for (i=0;i<NSYS;i++) {                      /* Clock */
        if (sys_list[i]<0) continue;
        sys=sys_list[i];
        switch (sys) {
            case SYS_GLO: k=1; break;
            case SYS_GAL: k=2; break;
            case SYS_CMP: k=3; break;
            case SYS_IRN: k=4; break;
            default:      k=0; break;
        }
        W[IC(k,opt)+nv*rtk->nx]=1.0;
        nv++;
    }
    for (i=0;i<NT(opt);i++) {
        W[IT(opt)+nv*rtk->nx]=1.0;              /* Troposphere */
        nv++;
    }
    for (i=0;i<MAXSAT;i++) {
        if (sat_list[i]==0) continue;
        W[II(sat_list[i],opt)+nv*rtk->nx]=1.0; /* Ionosphere */
        nv++;
    }
    return nv;
}
/* freq-ambiguity resolution by ILS ------------------------------------------*/
static int ppp_amb_ILS_FRQ(rtk_t *rtk, const obsd_t *obs, int n, const int *exc,
                           const nav_t *nav, const double *azel,
                           const double *x, const double *P, double *D,
                           double *a, double *N, int *sat1, int *sat2, int *frq)
{
#if 0
    const double *lam,thres_fact[]={3.0,2.5,2.0,1.5,1.2};
#else
    const double thres_fact[]={3.0,2.5,2.0,1.5,1.2};
#endif
    double *W,*Q,s[2],thres=0.0;
    int i,j,k,l,is=0,na=0,nb=0,nv=0;
    int trace_AR=0;

    if (strstr(rtk->opt.pppopt,"-TRACE_AR")) trace_AR=1;

    /* generate satellite SD */
    for (i=0;i<rtk->opt.nf;i++) {
        if (rtk->opt.freqopt==1&&i==1) continue;
        na+=gen_sat_sd(rtk,obs,n,exc,azel,i,sat1+na,sat2+na,frq+na);
    }
    if (na<=0) return 0;
    nb=na;

    /* freq-ambiguity SD-matrix */
    for (i=0;i<na;i++) {
#if 0
        lam=nav->lam[sat1[i]-1];
#else
        for(l=0;l<n;l++)if(sat1[i]==obs[l].sat)break;
#endif
        j=IB(sat1[i],frq[i],&rtk->opt);
        k=IB(sat2[i],frq[i],&rtk->opt);
#if 0
        D[j+i*rtk->nx]= 1.0/lam[frq[i]];
        D[k+i*rtk->nx]=-1.0/lam[frq[i]];
#else
        D[j+i*rtk->nx]= 1.0/(CLIGHT/sat2freq(obs[l].sat,obs[l].code[frq[i]],nav));
        D[k+i*rtk->nx]=-1.0/(CLIGHT/sat2freq(obs[l].sat,obs[l].code[frq[i]],nav));
#endif
    }
    /* a=D'*x, Q=D'*P*D */
    W=mat(rtk->nx,na); Q=mat(na,na);
    matmul("TN",na,1,rtk->nx,1.0,D,x,0.0,a);
    matmul("TN",na,rtk->nx,rtk->nx,1.0,D,P,0.0,W);
    matmul("NN",na,na,rtk->nx,1.0,W,D,0.0,Q);

    /* decorrelate search space */
    if (!decorr_space(rtk,a,Q,D,na,sat1,sat2,frq)) {
        free(W); free(Q);
        return 0;
    }
    for (i=0;i<rtk->opt.armaxiter&&na>=MIN_AMB_RES;i++) {

        /* integer least-square (a->N) */
        if (lambda_search(na,2,a,Q,N,s)||s[0]<=0.0) {
            free(W); free(Q);
            return 0;
        }
        if (trace_AR) {
            write_trace2(rtk,x,P,a,N,D,na,s);
        }

        // thres=rtk->opt.thresar[0];
        // if (na-MIN_AMB_RES<5) thres*=thres_fact[na-MIN_AMB_RES];
        thres=qf[4][na-1];

        /* validation by ratio-test */
        if (s[1]/s[0]>=thres) break;

        /* shrink search space */
        na=shrink_space(a,Q,D,1,na,rtk->nx);
        is++;
    }
    free(W); free(Q);

    rtk->sol.ratio=(float)MIN(s[1]/s[0],999.9);
    rtk->sol.thres=(float)thres;

    if (i>=rtk->opt.armaxiter||na<MIN_AMB_RES) return 0;

    /* shift sa1, sat2, and frq struct */
    for (i=is;i<nb;i++) {
        sat1[i-is]=sat1[i];
        sat2[i-is]=sat2[i];
        frq[i-is]=frq[i];
    }
    /* update fix flags */
    for (i=0;i<na;i++) {
        rtk->ssat[sat1[i]-1].fix[frq[i]]=rtk->ssat[sat2[i]-1].fix[frq[i]]=2;
    }
    return na;
}
/* ambiguity resolution by ILS (integer-least-square) ------------------------*/
static int ppp_amb_ILS(rtk_t *rtk, const obsd_t *obs, int n, int *exc,
                       const nav_t *nav, const double *azel, double *x,
                       double *P)
{
    const prcopt_t *opt=&rtk->opt;
    double *D,*R,*Qaa,*Qab,*Q,*W,*WQ,*aq,*dx,*QQ,*Pa,a[MAXOBS*NFREQ],aa[MAXOBS*NFREQ],N[MAXOBS*NFREQ*2];
    int i,j,k,l,na,nb=0,info,sys,sat1[MAXOBS*NFREQ],sat2[MAXOBS*NFREQ],frq[MAXOBS*NFREQ];
    int sys_list[NSYS]={-1,-1,-1,-1,-1},nsys=0,sat_list[MAXSAT]={0},nsat=0,nv=0;         /* system list */

    D=zeros(rtk->nx,n*NF(&rtk->opt));

    /* freq-ambiguity resolution */
    if (!(na=ppp_amb_ILS_FRQ(rtk,obs,n,exc,nav,azel,x,P,D,a,N,sat1,sat2,frq))) {
        free(D);
        return 0;
    }
    R=zeros(na,na);

    for (i=0;i<na;i++) {
        if (!(sys=satsys(sat1[i],NULL))) continue;
        switch (sys) {
            case SYS_GLO: k=1; break;
            case SYS_GAL: k=2; break;
            case SYS_CMP: k=3; break;
            case SYS_IRN: k=4; break;
            default:      k=0; break;
        }
        if (sys_list[k]<0) {
            sys_list[k] = sys;
            nsys++;
        }
        if (sat_list[sat1[i]-1]==0) {
            sat_list[sat1[i]-1]=sat1[i];
            nsat++;
        }
        if (sat_list[sat2[i]-1]==0) {
            sat_list[sat2[i]-1]=sat2[i];
            nsat++;
        }
    }
    nb=3+nsys+NT(opt)+nsat; /* number of states (position, clock bias, troposphere, ionosphere) */

    W=zeros(rtk->nx,na+nb);
    if ((nv=transformation(rtk,sat_list,sys_list,W))!=nb) {
        fprintf(stderr, "Wrong dimension of transformation matrix: nv=%d, nb= %d\n", nv, nb);
        free(D); free(W);
        return 0;
    }

    Qaa=zeros(na,na); Qab=zeros(nb,na); dx=zeros(nb,1); QQ=zeros(nb,na); Pa=zeros(nb,nb);
    WQ=mat(rtk->nx,na+nb); Q=mat(na+nb,na+nb); aq=mat(nb,1);
    for (i=0;i<na;i++) {
        j=IB(sat1[i],frq[i],&rtk->opt);
        k=IB(sat2[i],frq[i],&rtk->opt);
        for(l=0;l<n;l++)if(sat1[i]==obs[l].sat)break;
        W[j+nv*rtk->nx]= 1.0/(CLIGHT/sat2freq(obs[l].sat,obs[l].code[frq[i]],nav));
        W[k+nv*rtk->nx]=-1.0/(CLIGHT/sat2freq(obs[l].sat,obs[l].code[frq[i]],nav));
        nv++;
    }
    assert(nv==na+nb);

    /* Q=W'*P*W */
    matmul("TN",na+nb,rtk->nx,rtk->nx,1.0,W,P,0.0,WQ);
    matmul("NN",na+nb,na+nb,rtk->nx,1.0,WQ,W,0.0,Q);
    /* assign Qaa, Qab */
    for (i=0;i<na;i++) {
        for (j=0;j<na;j++) {
            Qaa[i+j*na]=Q[i+nb+(j+nb)*(na+nb)];
        }
        for (j=0;j<nb;j++) {
            Qab[j+i*nb]=Q[j+(i+nb)*(na+nb)];
        }
    }

    /* update states with integer ambiguity constraints */
    for (i=0;i<na;i++) {
        aa[i]=a[i]-N[i];
        a[i]=N[i]-a[i];
        R[i+i*na]=SQR(CONST_AMB);
    }

    if (!(info=matinv(Qaa,na))) {
        /* variation of fixed solution (xa=x-Qab*Qaa^-1*dx) */
        matmul("NN",na,1,na,1.0,Qaa,aa,0.0,aq);
        matmul("NN",nb,1,na,1.0,Qab,aq,0.0,dx);     /* xa = x-Qab*aq */
        /* covariance of fixed solution (Pa=P-Qab*Qaa^-1*Qab') */
        matmul("NN",nb,na,na,1.0,Qab,Qaa,0.0,QQ);   /* QQ = Qab*Qb^-1 */
        matmul("NT",nb,nb,na,1.0,QQ ,Qab,0.0,Pa);   /* Pa = P-QQ*Qab' */
        /* update states */

    }


    // if ((info=filter(x,P,D,a,R,rtk->nx,na))) {
    //     trace(1,"filter error (info=%d)\n",info);
    // }
    free(D); free(R);
    free(Qaa); free(Qab); free(W); free(Q); free(WQ); free(dx); free(QQ); free(Pa);
    return /*info?0:1*/info?1:0;
}
static int fix_sol_WL(rtk_t *rtk, double *sd_wl, int nwl, const int *sat1, const int *sat2,
                      double *x, double *P, int frq)
{
    int i,j0,k0,j1,k1,info;
    double *v,*H,*R,*xp,*Pp;

    v=zeros(nwl,1); H=zeros(rtk->nx,nwl); R=zeros(nwl,nwl); xp=mat(rtk->nx,1);
    Pp=zeros(rtk->nx,rtk->nx);
    matcpy(xp,x,rtk->nx,1); matcpy(Pp,P,rtk->nx,rtk->nx);

    for (i=0;i<nwl;i++) {
        if (rtk->opt.ambopt==AMBOPT_CYC) {
            j0 = IB(sat1[i],frq,&rtk->opt);       /* test sat, WL */
            k0 = IB(sat2[i],frq,&rtk->opt);       /* reference sat, WL */
            H[j0+i*rtk->nx]=-1.0;
            H[k0+i*rtk->nx]= 1.0;
            v[i] = ROUND(sd_wl[i])-sd_wl[i];
            R[i+i*nwl]=SQR(CONST_AMB);
        }
        else {
            j0=IB(sat1[i],0,&rtk->opt); /* test sat: f0 */
            j1=IB(sat1[i],1,&rtk->opt); /* test sat: f1 */
            k0=IB(sat2[i],0,&rtk->opt); /* reference sat: f0 */
            k1=IB(sat2[i],1,&rtk->opt); /* reference sat: f1 */
            H[j0+i*rtk->nx]=-1.0;
            H[k0+i*rtk->nx]= 1.0;
            H[j1+i*rtk->nx]=-1.0;
            H[k1+i*rtk->nx]= 1.0;
            v[i]=ROUND(sd_wl[i])-sd_wl[i];
            R[i+i*nwl]=SQR(CONST_AMB);
        }
    }
    /* update states with constraints */
    if ((info=filter(xp,Pp,H,v,R,rtk->nx,nwl))) {
        trace(1,"filter error (info=%d)\n",info);
        free(v); free(H); free(R);
        return 0;
    }
    matcpy(x,xp,rtk->nx,1);
    matcpy(P,Pp,rtk->nx,rtk->nx);
    free(v); free(H); free(R); free(xp);
    return 1;
}
/* fix narrow-lane ambiguity ------------------------------------------------ */
static int fix_amb_N1(rtk_t *rtk, const nav_t *nav, int nwl, const int *sat1, const int *sat2,
                      double *x, double *P)
{
    int i,j,k,m=0,n=0,l,na,min_fix=3,*sat1_n1,*sat2_n1,stat=0;
    double thres=0.33,sig=0.0,s[2],N[MAXOBS*NFREQ*2],*sd_n1,*n1,*H,*E,*Q;

    H=zeros(rtk->nx,nwl); E=mat(nwl,rtk->nx);
    sd_n1=mat(nwl,1); n1=zeros(nwl,2); Q=mat(nwl,nwl);
    sat1_n1=imat(nwl,1); sat2_n1=imat(nwl,1);

    for (i=0;i<nwl;i++) {
        j=IB(sat1[i],0,&rtk->opt); /* test sat, N1 */
        k=IB(sat2[i],0,&rtk->opt); /* reference sat, N1 */
        if (x[j]==0.0||x[k]==0.0) continue;
        if (rtk->ssat[sat1[i]-1].lock[0]<rtk->opt.minlock||rtk->ssat[sat1[i]-1].lock[1]<rtk->opt.minlock) continue;
        sat1_n1[m] = sat1[i];
        sat2_n1[m] = sat2[i];
        H[j+m*rtk->nx]=-1.0;
        H[k+m*rtk->nx]= 1.0;
        m++;
    }
    if (m<3) return 0;

    /* covariance of N1 ambiguities */
    matmul("TN",m,rtk->nx,rtk->nx,1.0,H,P,0.0,E);
    matmul("NN",m,m,rtk->nx,1.0,E,H,0.0,Q);

    /* keep symmetry of covariance matrix */
    for (i=0;i<m;i++) for (j=0;j<i;j++) {
        Q[i+j*m]=Q[j+i*m]=(Q[i+j*m]+Q[j+i*m])*0.5;
    }

    for (i=0;i<m;i++) {
        j=IB(sat1_n1[i],0,&rtk->opt); /* test sat, N1 */
        k=IB(sat2_n1[i],0,&rtk->opt); /* reference sat, N1 */
        sig = SQRT(Q[i+i*nwl]);
        if (conffunc(ROUND(sd_n1[i]),sd_n1[i],sig)>=0.9) {
            sd_n1[n] = rtk->x[k] - rtk->x[j];
            n1[n] = ROUND(sd_n1[n]);
            for (l=0;l<rtk->nx;l++) H[l+rtk->nx*n]=0.0;
            H[j+n*rtk->nx]=-1.0;
            H[k+n*rtk->nx]= 1.0;

            sat1_n1[n]=sat1_n1[i];
            sat2_n1[n]=sat2_n1[i];
            n++;
        }
    }
    for(i=n;i<nwl;i++) sat1_n1[i]=sat2_n1[i]=0;

    if (n<min_fix) {
        free(H); free(E); free(sd_n1); free(Q); free(sat1_n1); free(sat2_n1);
        return 0;
    }
    /* covariance of N1 ambiguities */
    matmul("TN",n,rtk->nx,rtk->nx,1.0,H,rtk->P,0.0,E);
    matmul("NN",n,n,rtk->nx,1.0,E,H,0.0,Q);

    /* keep symmetry of covariance matrix */
    for (i=0;i<n;i++) for (j=0;j<i;j++) {
        Q[i+j*n]=Q[j+i*n]=(Q[i+j*n]+Q[j+i*n])*0.5;
    }

    if (!decorr_space(rtk,sd_n1,Q,H,n,sat1_n1,sat2_n1,NULL)) {
        free(H); free(E); free(sd_n1); free(Q); free(sat1_n1); free(sat2_n1);
        return 0;
    }

    for (i=0;i<rtk->opt.armaxiter&&n>=0;i++) {
        /* integer least-square (a->N) */
        if (lambda_search(n,2,sd_n1,Q,N,s)||s[0]<=0.0) {
            free(Q);
            return 0;
        }

        thres=rtk->opt.thresar[0];

        /* validation by ratio-test */
        if (s[1]/s[0]>=thres) break;

        /* shrink search space */
        n=shrink_space(sd_n1,Q,H,1,n,rtk->nx);
    }

    rtk->sol.ratio=(float)MIN(s[1]/s[0],999.9);
    rtk->sol.thres=(float)thres;

    if (i>=rtk->opt.armaxiter||n<min_fix) return 0;

    /* update states with integer ambiguity constraints */
    stat = fix_sol_WL(rtk,N,n,sat1_n1,sat2_n1,x,P,0);

    /* update fix flags */
    for (i=0;i<n;i++) {
        rtk->ssat[sat1_n1[i]-1].fix[0]=rtk->ssat[sat2_n1[i]-1].fix[0]=2;
    }

    free(H); free(E); free(sd_n1); free(Q); free(sat1_n1); free(sat2_n1);
    return stat;
}
/* fix wide-lane ambiguity -------------------------------------------------- */
static int fix_amb_WL(rtk_t *rtk, const nav_t *nav, int na, const int *sat1, const int *sat2,
                      int *sat1_wl, int *sat2_wl, double *x, double *P)
{
    /* sat1: test sat, sat2: reference sat */
    ambc_t *amb1,*amb2;
    double *sd_wl,*var_wl,var0,var1,lam=0.0,frac;
    int i,j0,k0,j1,k1,sat,sys,nwl=0,min_fix=3;

    sd_wl=mat(na,1); var_wl=mat(na,1);

    for (i=0;i<na;i++) {
        sat = sat1[i]; sat1_wl[i]=0; sat2_wl[i]=0;
        if (rtk->opt.ambopt==AMBOPT_CYC) {
            j0 = IB(sat1[i],1,&rtk->opt);       /* test sat, WL */
            k0 = IB(sat2[i],1,&rtk->opt);       /* reference sat, WL */
        }
        else {
            j0 = IB(sat1[i],0,&rtk->opt);       /* test sat f=0*/
            j1 = IB(sat1[i],1,&rtk->opt);       /* test sat f=1*/
            k0 = IB(sat2[i],0,&rtk->opt);       /* reference sat f=0*/
            k1 = IB(sat2[i],1,&rtk->opt);       /* reference sat f=1*/
        }

        // lam=lam_LC(1,-1,0,sys);
        if (sat==sat2[i]) continue;
        sys = satsys(sat,NULL);
        amb1=rtk->ambc+sat1[i]-1;
        amb2=rtk->ambc+sat2[i]-1;

        if (amb1->wl==0.0||amb2->wl==0.0||amb1->LC[0]==0.0||amb2->LC[0]==0.0||amb2->n[0]<=rtk->opt.minlock) continue;

        /* single difference wide lane (cycle) */
        if (rtk->opt.ambopt==AMBOPT_CYC) {
            sd_wl[nwl]  = x[k0]-x[j0];
            var0 = P[k0+k0*rtk->nx];
            var1 = P[j0+j0*rtk->nx];
            var_wl[nwl] = var0 + var1 - 2*P[j0+k0*rtk->nx];
        }
        else {
            sd_wl[nwl] = amb2->wl-amb1->wl;
            var0=P[j0+j0*rtk->nx]+P[j1+j1*rtk->nx]-2*P[j0+j1*rtk->nx]; /* test: N2-N1 */
            var1=P[k0+k0*rtk->nx]+P[k1+k1*rtk->nx]-2*P[k0+k1*rtk->nx]; /* reference: N2-N1 */
            var_wl[nwl] = var0+var1-2*var0*var1;
//        var_wl[nwl] =rtk->P[j0+j0*rtk->nx]+rtk->P[j1+j1*rtk->nx]+rtk->P[k0+k0*rtk->nx]+rtk->P[k1+k1*rtk->nx]
//                -2*rtk->P[k0+k1*rtk->nx]+2*rtk->P[k1+j1*rtk->nx]
//                -2*rtk->P[k1+j0*rtk->nx]+2*rtk->P[k0+j1*rtk->nx]
//                -2*rtk->P[k0+j0*rtk->nx]+2*rtk->P[j0+j1*rtk->nx];
            var_wl[nwl]/=SQR(lam);
        }

        if (var0<0||var1<0||var_wl[nwl]<0) {

        }
        frac=fabs(ROUND(sd_wl[nwl])-sd_wl[nwl]);
        if (conffunc(ROUND(sd_wl[nwl]),sd_wl[nwl],SQRT(var_wl[nwl]))>=0.99&&
            frac<rtk->opt.thresar[2]) {
            sat1_wl[nwl]=sat;
            sat2_wl[nwl]=sat2[i];
            nwl++;
        }
    }
    if (nwl>=min_fix) {
        fix_sol_WL(rtk,sd_wl,nwl,sat1_wl,sat2_wl,x,P,1);
    }
    else {
        nwl=0;
    }
    free(sd_wl); free(var_wl);
    return nwl;
}
/* ambiguity resolution in ppp -----------------------------------------------*/
extern int ppp_ar(rtk_t *rtk, const obsd_t *obs, int n, int *exc,
                  const nav_t *nav, const double *azel, double *x, double *P)
{
    if (n<=0||rtk->opt.modear<ARMODE_CONT) return 0;

    double elmask;
    int i,j,m=0,stat=0,*NW,nwl=0,na=0,sat1[MAXOBS*NFREQ],sat2[MAXOBS*NFREQ],frq[MAXOBS*NFREQ];
//    int *sat1_wl,*sat2_wl;
    if (rtk->opt.ionoopt!=IONOOPT_EST||rtk->opt.nf<2) return 0;

    /* ambiguity combination */
    average_LC(rtk,obs,exc,n,nav,azel); /* narrowlane, LC1, widelane, LC2, extra widelane, LC3 */

    return ppp_amb_ILS(rtk,obs,n,exc,nav,azel,x,P);

//    trace(3,"pppamb: time=%s n=%d\n",time_str(obs[0].time,0),n);
//
//    elmask = rtk->opt.elmaskar>0.0?rtk->opt.elmaskar:rtk->opt.elmin;
//
//    NW=imat(n*n,1);
//
//    /* average LC */
//    average_LC(rtk,obs,n,nav,azel); /* Wide lane: LC1, Extra Wide lane: LC2 */
//
//    /* generate satellite SD */
//    na+=gen_sat_sd(rtk,obs,n,exc,azel,0,sat1+na,sat2+na,frq+na);
//    sat1_wl=imat(na,1); sat2_wl=imat(na,1);
//
//    /* fix wide-lane ambiguity */
//    nwl = fix_amb_WL(rtk,nav,na,sat1,sat2,sat1_wl,sat2_wl,x,P);
//    if (nwl) {
//        stat = fix_amb_N1(rtk,nav,nwl,sat1_wl,sat2_wl,x,P);
//    }
//
//#if 0
//    /* ambiguity resolution by WL/NL for iono-free LC */
//    if (rtk->opt.ionoopt==IONOOPT_IFLC) {
//        return ppp_amb_IFLC(rtk,obs,n,exc,nav,azel,x,P);
//    }
//    /* ambiguity resolution by ILS */
//    else {
//        return ppp_amb_ILS(rtk,obs,n,exc,nav,azel,x,P);
//    }
//#endif
//    free(NW); free(sat1_wl); free(sat2_wl);
//
//    return stat;
}