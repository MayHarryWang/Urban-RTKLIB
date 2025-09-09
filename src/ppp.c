/*------------------------------------------------------------------------------
* ppp.c : precise point positioning
*
*          Copyright (C) 2010-2020 by T.TAKASU, All rights reserved.
*
* options : -DIERS_MODEL  use IERS tide model
*           -DOUTSTAT_AMB output ambiguity parameters to solution status
*
* references :
*    [1] D.D.McCarthy, IERS Technical Note 21, IERS Conventions 1996, July 1996
*    [2] D.D.McCarthy and G.Petit, IERS Technical Note 32, IERS Conventions
*        2003, November 2003
*    [3] D.A.Vallado, Fundamentals of Astrodynamics and Applications 2nd ed,
*        Space Technology Library, 2004
*    [4] J.Kouba, A Guide to using International GNSS Service (IGS) products,
*        May 2009
*    [5] RTCM Paper, April 12, 2010, Proposed SSR Messages for SV Orbit Clock,
*        Code Biases, URA
*    [6] MacMillan et al., Atmospheric gradients and the VLBI terrestrial and
*        celestial reference frames, Geophys. Res. Let., 1997
*    [7] G.Petit and B.Luzum (eds), IERS Technical Note No. 36, IERS
*         Conventions (2010), 2010
*    [8] J.Kouba, A simplified yaw-attitude model for eclipsing GPS satellites,
*        GPS Solutions, 13:1-12, 2009
*    [9] F.Dilssner, GPS IIF-1 satellite antenna phase center and attitude
*        modeling, InsideGNSS, September, 2010
*    [10] F.Dilssner, The GLONASS-M satellite yaw-attitude model, Advances in
*        Space Research, 2010
*    [11] IGS MGEX (http://igs.org/mgex)
*
* version : $Revision:$ $Date:$
* history : 2010/07/20 1.0  new
*                           added api:
*                               tidedisp()
*           2010/12/11 1.1  enable exclusion of eclipsing satellite
*           2012/02/01 1.2  add gps-glonass h/w bias correction
*                           move windupcorr() to rtkcmn.c
*           2013/03/11 1.3  add otl and pole tides corrections
*                           involve iers model with -DIERS_MODEL
*                           change initial variances
*                           suppress acos domain error
*           2013/09/01 1.4  pole tide model by iers 2010
*                           add mode of ionosphere model off
*           2014/05/23 1.5  add output of trop gradient in solution status
*           2014/10/13 1.6  fix bug on P0(a[3]) computation in tide_oload()
*                           fix bug on m2 computation in tide_pole()
*           2015/03/19 1.7  fix bug on ionosphere correction for GLO and BDS
*           2015/05/10 1.8  add function to detect slip by MW-LC jump
*                           fix ppp solution problem with large clock variance
*           2015/06/08 1.9  add precise satellite yaw-models
*                           cope with day-boundary problem of satellite clock
*           2015/07/31 1.10 fix bug on nan-solution without glonass nav-data
*                           pppoutsolsat() -> pppoutstat()
*           2015/11/13 1.11 add L5-receiver-dcb estimation
*                           merge post-residual validation by rnx2rtkp_test
*                           support support option opt->pppopt=-GAP_RESION=nnnn
*           2016/01/22 1.12 delete support for yaw-model bug
*                           add support for ura of ephemeris
*           2018/10/10 1.13 support api change of satexclude()
*           2020/11/30 1.14 use sat2freq() to get carrier frequency
*                           use E1-E5b for Galileo iono-free LC
*-----------------------------------------------------------------------------*/
#include "../include/rtklib.h"

obsd_t *pre_obs;
int pre_obsn;
int Gsys[NSYS] = {-1,-1,-1,-1,-1};         /* system list */
static double pre_rr[3]={0.0};      /* previous precise point solution */
static double pre_rr_[3]={0.0};     /* previous LS solution */
static double pre_cdtr[6]={0.0};    /* previous receiver bias */

#define SQR(x)      ((x)*(x))
#define SQRT(x)     ((x)<=0.0||(x)!=(x)?0.0:sqrt(x))
#define MAX(x,y)    ((x)>(y)?(x):(y))
#define MIN(x,y)    ((x)<(y)?(x):(y))
#define ROUND(x)    (int)floor((x)+0.5)

#define PPP_NFREQ   4               /* number of freq. for PPP */
#define SOLQ_FIX_WL 99              /* solution status: wide-lane fixed */
#define POST_FIX    9               /* posterior check after fixing */

#define MAX_ITER    8               /* max number of iterations */
#define MAX_STD_FIX 0.15            /* max std-dev (3d) to fix solution */
#define MIN_NSAT_SOL 4              /* min satellite number for solution */
#define THRES_REJECT 4.0            /* reject threshold of posfit-res (sigma) */
#define THRES_DOPINNO 5.0           /* reject Doppler innovations */

#define THRES_MW_JUMP 10.0
#define THRES_TDCP_CS   1.0
#define TDCP_DOP_DTTOL  1.0         /* maximum of time interval between epochs (sec) */

#define VAR_POS     SQR(60.0)       /* init variance receiver position (m^2) */
#define VAR_VEL     SQR(10.0)       /* init variance of receiver vel ((m/s)^2) */
#define VAR_ACC     SQR(10.0)       /* init variance of receiver acc ((m/ss)^2) */
#define VAR_CLK     SQR(60.0)       /* init variance receiver clock (m^2) */
#define VAR_CLKR    SQR(10.0)        /* init variance receiver clock drift ((m/s)^2) */
#define VAR_ZTD     SQR( 0.6)       /* init variance ztd (m^2) */
#define VAR_GRA     SQR(0.01)       /* init variance gradient (m^2) */
#define VAR_IFB     SQR(30.0)       /* init variance ifb (m^2) */
#define VAR_BIAS    SQR(60.0)       /* init variance phase-bias (m^2) */
#define VAR_BIAS_CYC SQR(50.0)      /* init variance phase-bias (cyc^2)  */
#define VAR_IONO    SQR(60.0)       /* init variance iono-delay */
#define VAR_GLO_IFB SQR( 0.6)       /* variance of glonass ifb */
//#define VAR_PREPOS  SQR(60.0)     /* init variance of previous position */
//#define VAR_PRECLK  SQR(0.0)     /* init variance of previous receiver clock bias */

#define UNC_CLKR    10

#define ERR_SAAS    0.3             /* saastamoinen model error std (m) */
#define ERR_BRDCI   0.5             /* broadcast iono model error factor */
#define ERR_CBIAS   0.3             /* code bias error std (m) */
#define REL_HUMI    0.7             /* relative humidity for saastamoinen model */
#define GAP_RESION  120             /* default gap to reset ionos parameters (ep) */

#define EFACT_GPS_L5 5.0           /* error factor of GPS/QZS L5 */

#define MUDOT_GPS   (0.00836*D2R)   /* average angular velocity GPS (rad/s) */
#define MUDOT_GLO   (0.00888*D2R)   /* average angular velocity GLO (rad/s) */
#define EPS0_GPS    (13.5*D2R)      /* max shadow crossing angle GPS (rad) */
#define EPS0_GLO    (14.2*D2R)      /* max shadow crossing angle GLO (rad) */
#define T_POSTSHADOW 1800.0         /* post-shadow recovery time (s) */
#define QZS_EC_BETA 20.0            /* max beta angle for qzss Ec (deg) */

/* number and index of states */
#define NF(opt)     ((opt)->ionoopt==IONOOPT_IFLC?1:(opt)->nf)
#define NP(opt)     ((opt)->dynamics?9:(opt)->doppler_vel?6:3)      /* Doppler aiding state number */
//#define NPREP(opt)  ((opt)->tdcp_vel?3:0)                           /* previous position */
#define NC(opt)     (NSYS+1) /* BDS3 and BDS2 */
//#define NPREC(opt)  ((opt)->tdcp_vel?NSYS:0)                        /* previous clock bias */
#define NCd(opt)    ((opt)->doppler_vel?1:0)                        /* Clock drift */
#define NT(opt)     ((opt)->tropopt<TROPOPT_EST?0:((opt)->tropopt==TROPOPT_EST?1:3))
#define NI(opt)     ((((opt)->ionoopt!=IONOOPT_EST)&&((opt)->ionoopt!=IONOOPT_EST_ADPT))?0:MAXSAT)
#define N3(opt)     (NF(opt)>=3?NC(opt):0)   /* 3rd-frequency receivre bias */
#define N4(opt)     (NF(opt)>=4?NC(opt):0)   /* 4th-frequency receivre bias */
#define NR(opt)     (NP(opt)+NC(opt)+NCd(opt)+NT(opt)+NI(opt)+N3(opt)+N4(opt))
#define NB(opt)     (NF(opt)*MAXSAT)
#define NX(opt)     (NR(opt)+NB(opt))
#define IV(opt)     3
//#define IPREP(opt)  NP(opt)             /* IP,IV,IPREP,IC,ICd,IPREC,IT,II,ID,IB */
#define IC(s,opt)   (NP(opt)+(s))
#define ICd(opt)    (NP(opt)+NC(opt))   /* Clock drift */
//#define IPREC(s,opt)(NP(opt)+NPREP(opt)+NC(opt)+NCd(opt)+(s))
#define IT(opt)     (NP(opt)+NC(opt)+NCd(opt))
#define II(s,opt)   (NP(opt)+NC(opt)+NT(opt)+NCd(opt)+(s)-1)
#define I3(s,opt)   (NP(opt)+NC(opt)+NT(opt)+NI(opt)+NCd(opt)+(s))
#define I4(s,opt)   (NP(opt)+NC(opt)+NT(opt)+NI(opt)+NCd(opt)+N3(opt)+(s))
#define IB(s,f,opt) (NR(opt)+MAXSAT*(f)+(s)-1)

#define NUM_BDSIGSO    12
#define NUM_BDSMEO     29
/* BeiDou satellite code bias */
static const double igso_coef[3][10] = {
        {-0.55,-0.40,-0.34,-0.23,-0.15,-0.04,0.09,0.19,0.27,0.35},	// B1
        {-0.71,-0.36,-0.33,-0.19,-0.14,-0.03,0.08,0.17,0.24,0.33},	// B2
        {-0.27,-0.23,-0.21,-0.15,-0.11,-0.04,0.05,0.14,0.19,0.32},	// B3
};

static const double meo_coef[3][10] = {
        {-0.47,-0.38,-0.32,-0.23,-0.11,0.06,0.34,0.69,0.97,1.05},	  // B1
        {-0.40,-0.31,-0.26,-0.18,-0.06,0.09,0.28,0.48,0.64,0.69},	  // B2
        {-0.22,-0.15,-0.13,-0.10,-0.04,0.05,0.14,0.27,0.36,0.47},	  // B3
};
/* BeiDou IGSO satellites */
static const int bds_igso[NUM_BDSIGSO] = {6,7,8,9,10,13,16,31,38,39,40,56};
static const int bds_meo[NUM_BDSMEO] = {11,12,14,19,20,21,22,23,24,25,26,27,28,29,30,
                                     32,33,34,35,36,37,41,42,43,44,45,46,57,58};

/* global states index -------------------------------------------------------*/
static int Gobs[MAXSAT]={0};                /* stack observation struct */
static int Gamb[MAXSAT][NFREQ]={0};         /* stack ambiguity struct */

/* standard deviation of state -----------------------------------------------*/
static double STD(rtk_t *rtk, int i)
{
    if (rtk->sol.stat==SOLQ_FIX) return SQRT(rtk->Pa[i+i*rtk->nx]);
    return SQRT(rtk->P[i+i*rtk->nx]);
}
/* write solution status for PPP ---------------------------------------------*/
extern int pppoutstat(rtk_t *rtk, char *buff)
{
    ssat_t *ssat;
    double tow,pos[3],vel[3],acc[3],*x;
    int i,j,week;
    char id[32],*p=buff;

    if (!rtk->sol.stat) return 0;

    trace(3,"pppoutstat:\n");

    tow=time2gpst(rtk->sol.time,&week);

    x=rtk->sol.stat==SOLQ_FIX?rtk->xa:rtk->x;

    /* receiver position */
    p+=sprintf(p,"$POS,%d,%.3f,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n",week,tow,
               rtk->sol.stat,x[0],x[1],x[2],STD(rtk,0),STD(rtk,1),STD(rtk,2));

    /* receiver velocity and acceleration */
    if (rtk->opt.dynamics) {
        ecef2pos(rtk->sol.rr,pos);
        ecef2enu(pos,rtk->x+3,vel);
        ecef2enu(pos,rtk->x+6,acc);
        p+=sprintf(p,"$VELACC,%d,%.3f,%d,%.4f,%.4f,%.4f,%.5f,%.5f,%.5f,%.4f,%.4f,"
                   "%.4f,%.5f,%.5f,%.5f\n",week,tow,rtk->sol.stat,vel[0],vel[1],
                   vel[2],acc[0],acc[1],acc[2],0.0,0.0,0.0,0.0,0.0,0.0);
    }
    /* receiver velocity based on Doppler */
    if (rtk->opt.doppler_vel) {
        p+=sprintf(p,"$VEL,%d,%.3f,%d,%.4f,%.4f,%.4f,%.4f,%.4f,"
                     "%.4f,%.5f,%.5f,%.5f\n",week,tow,rtk->sol.stat,rtk->x[3],rtk->x[4],
                     rtk->x[5],0.0,0.0,0.0,0.0,0.0,0.0);
    }
    /* receiver clocks */
    i=IC(0,&rtk->opt);
    p+=sprintf(p,"$CLK,%d,%.3f,%d,%d,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f\n",
               week,tow,rtk->sol.stat,1,x[i]*1E9/CLIGHT,x[i+1]*1E9/CLIGHT,
               x[i+2]*1E9/CLIGHT,x[i+3]*1E9/CLIGHT,STD(rtk,i)*1E9/CLIGHT,
               STD(rtk,i+1)*1E9/CLIGHT,STD(rtk,i+2)*1E9/CLIGHT,
               STD(rtk,i+3)*1E9/CLIGHT);

    /* tropospheric parameters */
    if (rtk->opt.tropopt==TROPOPT_EST||rtk->opt.tropopt==TROPOPT_ESTG) {
        i=IT(&rtk->opt);
        p+=sprintf(p,"$TROP,%d,%.3f,%d,%d,%.4f,%.4f\n",week,tow,rtk->sol.stat,
                   1,x[i],STD(rtk,i));
    }
    if (rtk->opt.tropopt==TROPOPT_ESTG) {
        i=IT(&rtk->opt);
        p+=sprintf(p,"$TRPG,%d,%.3f,%d,%d,%.5f,%.5f,%.5f,%.5f\n",week,tow,
                   rtk->sol.stat,1,x[i+1],x[i+2],STD(rtk,i+1),STD(rtk,i+2));
    }
    /* ionosphere parameters */
    if (rtk->opt.ionoopt==IONOOPT_EST||rtk->opt.ionoopt==IONOOPT_EST_ADPT) {
        for (i=0;i<MAXSAT;i++) {
            ssat=rtk->ssat+i;
            if (!ssat->vs) continue;
            j=II(i+1,&rtk->opt);
            if (rtk->x[j]==0.0) continue;
            satno2id(i+1,id);
            p+=sprintf(p,"$ION,%d,%.3f,%d,%s,%.1f,%.1f,%.4f,%.4f\n",week,tow,
                       rtk->sol.stat,id,rtk->ssat[i].azel[0]*R2D,
                       rtk->ssat[i].azel[1]*R2D,x[j],STD(rtk,j));
        }
    }
#ifdef OUTSTAT_AMB
    /* ambiguity parameters */
    int k;
    for (i=0;i<MAXSAT;i++) for (j=0;j<NF(&rtk->opt);j++) {
        k=IB(i+1,j,&rtk->opt);
        if (rtk->x[k]==0.0) continue;
        satno2id(i+1,id);
        p+=sprintf(p,"$AMB,%d,%.3f,%d,%s,%d,%.4f,%.4f\n",week,tow,
                   rtk->sol.stat,id,j+1,x[k],STD(rtk,k));
    }
#endif
    return (int)(p-buff);
}
/* write atmospheric solution status -----------------------------------------*/
extern int atmoutstat(rtk_t *rtk, char *buff)
{
    ssat_t *ssat;
    double tow,pos[3],vel[3],acc[3],*x,zhd,frq,sys;
    const double zazel[]={0.0,PI/2.0};
    int i,j,week;
    char id[32],*p=buff;

    if (!rtk->sol.stat) return 0;

    trace(3,"atmoutstat:\n");

    /* zenith hydrostatic delay */
    ecef2pos(rtk->sol.rr,pos);
    tow=time2gpst(rtk->sol.time,&week);

    zhd=tropmodel(rtk->sol.time,pos,zazel,0.0);

    x=rtk->sol.stat==SOLQ_FIX?rtk->xa:rtk->x;

    /* receiver position */
    p+=sprintf(p,"$POS,%d,%.3f,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n",week,tow,
               rtk->sol.stat,x[0],x[1],x[2],STD(rtk,0),STD(rtk,1),STD(rtk,2));

    /* wet tropospheric delay */
    if (rtk->opt.tropopt==TROPOPT_EST||rtk->opt.tropopt==TROPOPT_ESTG) {
        i=IT(&rtk->opt);
        p+=sprintf(p,"$ZWD,%d,%.3f,%d,%d,%.4f,%.4f\n",week,tow,rtk->sol.stat,
                   1,x[i]-zhd,STD(rtk,i));
    }

    /* ionospheric parameters */
    if (rtk->opt.ionoopt==IONOOPT_EST||rtk->opt.ionoopt==IONOOPT_EST_ADPT) {
        for (i=0;i<MAXSAT;i++) {
            ssat=rtk->ssat+i;
            if (!ssat->vs) continue;
            j=II(i+1,&rtk->opt);
            if (rtk->x[j]==0.0) continue;
            satno2id(i+1,id);
            p+=sprintf(p,"$ION,%d,%.3f,%d,%s,%.1f,%.1f,%.4f,%.4f\n",week,tow,
                       rtk->sol.stat,id,rtk->ssat[i].azel[0]*R2D,
                       rtk->ssat[i].azel[1]*R2D,x[j],STD(rtk,j));
        }
    }
    /* ambiguity parameters */
    int k;
    for (i=0;i<MAXSAT;i++) for (j=0;j<NF(&rtk->opt);j++) {
        k=IB(i+1,j,&rtk->opt);
        if (rtk->x[k]==0.0) continue;
        satno2id(i+1,id);
        sys=satsys(i+1,NULL);
        p+=sprintf(p,"$AMB,%d,%.3f,%d,%s,%d,%.4f,%.4f\n",week,tow,
                   rtk->sol.stat,id,j+1,x[k],STD(rtk,k));
    }
    return (int)(p-buff);
}
/* noise variance of LC (m) --------------------------------------------------*/
static double var_LC(int i, int j, int k, double sig)
{
    const double f1=FREQL1,f2=FREQL2,f5=FREQL5;

    return (SQR(i*f1)+SQR(j*f2)+SQR(k*f5))/SQR(i*f1+j*f2+k*f5)*SQR(sig);
}
/* wave length of LC (m) -----------------------------------------------------*/
static double lam_LC(int i, int j, int k, const int sat, const uint8_t *code, const nav_t *nav)
{
    double f1,f2,f5;
    f1=sat2freq(sat,code[0],nav);
    f2=sat2freq(sat,code[1],nav);
    f5=sat2freq(sat,code[2],nav);

    return CLIGHT/(i*f1+j*f2+k*f5);
}
/* carrier-phase LC (m) -------------------------------------------------------------*/
static double L_LC(int i, int j, int k, const int sat, const uint8_t *code, const nav_t *nav, const double *L)
{
    double f1=0.0,f2=0.0,f5=0.0;
    double L1,L2,L5;

    f1=sat2freq(sat,code[0],nav);
    f2=sat2freq(sat,code[1],nav);
    f5=sat2freq(sat,code[2],nav);

    if ((i&&!L[0]&&!f1)||(j&&!L[1]&&!f2)||(k&&!L[2]&&!f5)) {
        return 0.0;
    }
    L1=L[0];
    L2=L[1];
    L5=L[2];
    return (i*f1*L1+j*f2*L2+k*f5*L5)/(i*f1+j*f2+k*f5);
}
/* pseudorange LC (m) --------------------------------------------------------*/
static double P_LC(int i, int j, int k, const int sat, const uint8_t *code, const nav_t *nav, const double *P)
{
    double f1=0.0,f2=0.0,f5=0.0;
    double P1,P2,P5;

    f1=sat2freq(sat,code[0],nav);
    f2=sat2freq(sat,code[1],nav);
    f5=sat2freq(sat,code[2],nav);

    if ((i&&!P[0]&&!f1)||(j&&!P[1]&&!f2)||(k&&!P[2]&&!f5)) {
        return 0.0;
    }
    P1=P[0];
    P2=P[1];
    P5=P[2];
    return (i*f1*P1+j*f2*P2+k*f5*P5)/(i*f1+j*f2+k*f5);
}
/* exclude meas of eclipsing satellite (block IIA) ---------------------------*/
extern void testeclipse(const obsd_t *obs, int n, const nav_t *nav, double *rs)
{
    double rsun[3],esun[3],r,ang,erpv[5]={0},cosa;
    int i,j;
    const char *type;

    trace(3,"testeclipse:\n");

    /* unit vector of sun direction (ecef) */
    sunmoonpos(gpst2utc(obs[0].time),erpv,rsun,NULL,NULL);
    normv3(rsun,esun);

    for (i=0;i<n;i++) {
        type=nav->pcvs[obs[i].sat-1].type;

        if ((r=norm(rs+i*6,3))<=0.0) continue;

        /* only block IIA */
        if (*type&&!strstr(type,"BLOCK IIA")) continue;

        /* sun-earth-satellite angle */
        cosa=dot(rs+i*6,esun,3)/r;
        cosa=cosa<-1.0?-1.0:(cosa>1.0?1.0:cosa);
        ang=acos(cosa);

        /* test eclipse */
        if (ang<PI/2.0||r*sin(ang)>RE_WGS84) continue;

        trace(3,"eclipsing sat excluded %s sat=%2d\n",time_str(obs[0].time,0),
              obs[i].sat);

        for (j=0;j<3;j++) rs[j+i*6]=0.0;
    }
}
/* nominal yaw-angle ---------------------------------------------------------*/
static double yaw_nominal(double beta, double mu)
{
    if (fabs(beta)<1E-12&&fabs(mu)<1E-12) return PI;
    return atan2(-tan(beta),sin(mu))+PI;
}
/* yaw-angle of satellite ----------------------------------------------------*/
extern int yaw_angle(int sat, const char *type, int opt, double beta, double mu,
                     double *yaw)
{
    *yaw=yaw_nominal(beta,mu);
    return 1;
}
/* satellite attitude model --------------------------------------------------*/
static int sat_yaw(gtime_t time, int sat, const char *type, int opt,
                   const double *rs, double *exs, double *eys)
{
    double rsun[3],ri[6],es[3],esun[3],n[3],p[3],en[3],ep[3],ex[3],E,beta,mu;
    double yaw,cosy,siny,erpv[5]={0};
    int i;

    sunmoonpos(gpst2utc(time),erpv,rsun,NULL,NULL);

    /* beta and orbit angle */
    matcpy(ri,rs,6,1);
    ri[3]-=OMGE*ri[1];
    ri[4]+=OMGE*ri[0];
    cross3(ri,ri+3,n);
    cross3(rsun,n,p);
    if (!normv3(rs,es)||!normv3(rsun,esun)||!normv3(n,en)||
        !normv3(p,ep)) return 0;
    beta=PI/2.0-acos(dot(esun,en,3));
    E=acos(dot(es,ep,3));
    mu=PI/2.0+(dot(es,esun,3)<=0?-E:E);
    if      (mu<-PI/2.0) mu+=2.0*PI;
    else if (mu>=PI/2.0) mu-=2.0*PI;

    /* yaw-angle of satellite */
    if (!yaw_angle(sat,type,opt,beta,mu,&yaw)) return 0;

    /* satellite fixed x,y-vector */
    cross3(en,es,ex);
    cosy=cos(yaw);
    siny=sin(yaw);
    for (i=0;i<3;i++) {
        exs[i]=-siny*en[i]+cosy*ex[i];
        eys[i]=-cosy*en[i]-siny*ex[i];
    }
    return 1;
}
/* phase windup model --------------------------------------------------------*/
static int model_phw(gtime_t time, int sat, const char *type, int opt,
                     const double *rs, const double *rr, double *phw)
{
    double exs[3],eys[3],ek[3],exr[3],eyr[3],eks[3],ekr[3],E[9];
    double dr[3],ds[3],drs[3],r[3],pos[3],cosp,ph;
    int i;

    if (opt<=0) return 1; /* no phase windup */

    /* satellite yaw attitude model */
    if (!sat_yaw(time,sat,type,opt,rs,exs,eys)) return 0;

    /* unit vector satellite to receiver */
    for (i=0;i<3;i++) r[i]=rr[i]-rs[i];
    if (!normv3(r,ek)) return 0;

    /* unit vectors of receiver antenna */
    ecef2pos(rr,pos);
    xyz2enu(pos,E);
    exr[0]= E[1]; exr[1]= E[4]; exr[2]= E[7]; /* x = north */
    eyr[0]=-E[0]; eyr[1]=-E[3]; eyr[2]=-E[6]; /* y = west  */

    /* phase windup effect */
    cross3(ek,eys,eks);
    cross3(ek,eyr,ekr);
    for (i=0;i<3;i++) {
        ds[i]=exs[i]-ek[i]*dot(ek,exs,3)-eks[i];
        dr[i]=exr[i]-ek[i]*dot(ek,exr,3)+ekr[i];
    }
    cosp=dot(ds,dr,3)/norm(ds,3)/norm(dr,3);
    if      (cosp<-1.0) cosp=-1.0;
    else if (cosp> 1.0) cosp= 1.0;
    ph=acos(cosp)/2.0/PI;
    cross3(ds,dr,drs);
    if (dot(ek,drs,3)<0.0) ph=-ph;

    *phw=ph+floor(*phw-ph+0.5); /* in cycle */
    return 1;
}
/* measurement error variance ------------------------------------------------*/
static double varerr(int sat, int sys, double el, double snr_rover,
                     int f, const prcopt_t *opt, const obsd_t *obs)
{
    double a,b,e;
    double snr_max=opt->err[5];
    double fact=1.0;
    double sinel=sin(el),var,el_deg=el*R2D;
    double w_s=1.0+10.0*exp(-el_deg/10.0);
    int frq,code,nd;
    frq=f/2;code=f%2; /* 0=phase, 1=code */
    /* increase variance for pseudoranges */
    if (code) fact=opt->eratio[frq];
    if (fact<=0.0) fact=opt->eratio[0];
    /* adjust variances for constellation */
    switch (sys) {
        case SYS_GPS: fact*=EFACT_GPS;break;
        case SYS_GLO: fact*=EFACT_GLO;break;
        case SYS_GAL: fact*=EFACT_GAL;break;
        case SYS_SBS: fact*=EFACT_SBS;break;
        case SYS_QZS: fact*=EFACT_QZS;break;
        case SYS_CMP: fact*=EFACT_CMP;break;
        case SYS_IRN: fact*=EFACT_IRN;break;
        default:      fact*=EFACT_GPS;break;
    }
    if (sys==SYS_GPS||sys==SYS_QZS) {
        if (frq==2) fact*=EFACT_GPS_L5; /* GPS/QZS L5 error factor */
    }
    /* adjust variance for config parameters */
    a=fact*opt->err[1];  /* base term */
    b=fact*opt->err[2];  /* el term */
    /* calculate variance */
    if (opt->weightopt==WEIGHTOPT_EXP) {
        var=a*a*w_s;
    }
    else {
        var=(a*a+b*b/sinel/sinel);
    }
    if (opt->err[6]>0) {  /* add SNR term */
        e=fact*opt->err[6];
        var+=e*e*(pow(10,0.1*MAX(snr_max-snr_rover,0)));
    }
    if (opt->err[7]>0.0) {   /* add rcvr stdevs term */
        if (code) var+=SQR(opt->err[7]*0.01*(1<<(obs->Pstd[frq]+5))); /* 0.01*2^(n+5) */
        else var+=SQR(opt->err[7]*obs->Lstd[frq]*0.004*0.2); /* 0.004 cycles -> m) */
    }

    var*=(opt->ionoopt==IONOOPT_IFLC)?SQR(3.0):1.0;
    return var;
}
/* initialize state and covariance -------------------------------------------*/
static void initx(rtk_t *rtk, double xi, double var, int i)
{
    int j;
    rtk->x[i]=xi;
    for (j=0;j<rtk->nx;j++) {
        rtk->P[i+j*rtk->nx]=rtk->P[j+i*rtk->nx]=i==j?var:0.0;
    }
}
/* geometry-free phase measurement -------------------------------------------*/
static double gfmeas(const obsd_t *obs, const nav_t *nav, int f)
{
    double freq1,freq2;

    freq1=sat2freq(obs->sat,obs->code[0],nav);
    freq2=sat2freq(obs->sat,obs->code[f],nav);
    if (freq1==0.0||freq2==0.0||obs->L[0]==0.0||obs->L[f]==0.0) return 0.0;
    return (obs->L[0]/freq1-obs->L[f]/freq2)*CLIGHT;
}
/* Melbourne-Wubbena linear combination --------------------------------------*/
static double mwmeas(const obsd_t *obs, const nav_t *nav)
{
    double freq1,freq2;

    freq1=sat2freq(obs->sat,obs->code[0],nav);
    freq2=sat2freq(obs->sat,obs->code[1],nav);

    if (freq1==0.0||freq2==0.0||obs->L[0]==0.0||obs->L[1]==0.0||
        obs->P[0]==0.0||obs->P[1]==0.0) return 0.0;
    trace(3,"mwmeas: %12.1f %12.1f %15.3f %15.3f %15.3f %15.3f %d %d\n",freq1,freq2,obs->L[0],obs->L[1],obs->P[0],obs->P[1],obs->code[0],obs->code[1]);
    return (obs->L[0]-obs->L[1])*CLIGHT/(freq1-freq2)-
           (freq1*obs->P[0]+freq2*obs->P[1])/(freq1+freq2);
}
/* BDS IGSO/MEO/GEO type -----------------------------------------------------
* return : None =  0
*          IGSO =  1 (6,7,8,9,10,13,16,31,38,39,40,56)
*          MEO  =  2 (11,12,14,19-30,32-37,41-46,57,58)
*-----------------------------------------------------------------------------*/
static int bds_type(const int prn)
{
    int i,type = 0;
    if (prn<0) return type;
    for (i=0;i<NUM_BDSMEO;i++) {
        if (prn==bds_meo[i]) {
            type = 2;
            return type;
        }
    }
    for (i=0;i<NUM_BDSIGSO;i++) {
        if (prn==bds_igso[i]) {
            type = 1;
            return type;
        }
    }
    return type;
}
/* Multipath correction for BDS IGSO/MEO -------------------------------------*/
static double bds_corr(const int sat, const int code, const double* azel)
{
    double el_lvl;
    int type,sys,prn,code_idx = 0, el_idx;
    sys=satsys(sat,&prn);
    if (code==CODE_L2I) code_idx=1;
    else if (code==CODE_L7I) code_idx=2;
    else if (code==CODE_L6I) code_idx=3;
    if (code_idx==0) return 0;
    if ((el_lvl = azel[1] * R2D / 10.0) < 0.0) return 0;

    el_idx = (int)floor(el_lvl);
    type   = bds_type(prn);
    if (type==0) return 0;
    if (type==1) {
        if (el_idx<=0)
            return igso_coef[code_idx-1][0];
        else if (el_idx>=9)
            return igso_coef[code_idx-1][9];
        else {
            return igso_coef[code_idx-1][el_idx]*(1.0-el_lvl+el_idx)+igso_coef[code_idx-1][el_idx+1]*(el_lvl-el_idx);
        }
    }
    if (type==2) {
        if (el_idx<=0)
            return meo_coef[code_idx-1][0];
        else if (el_idx>=9)
            return meo_coef[code_idx-1][9];
        else {
            return meo_coef[code_idx-1][el_idx]*(1.0-el_lvl+el_idx)+meo_coef[code_idx-1][el_idx+1]*(el_lvl-el_idx);
        }
    }
    return 0;
}
static void searchosb(const gtime_t obs_time, const nav_t *nav, const int sat, const int sys,
                        const int code, double *cb, double *pb)
{
    int i,j,k,index,code_ix;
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

    *cb = nav->osb[index].c_osb[sat-1][code_ix];
    *pb = nav->osb[index].l_osb[sat-1][code_ix];
}
/* antenna corrected measurements --------------------------------------------*/
static void corr_meas(const obsd_t *obs, const nav_t *nav, const double *azel,
                      const prcopt_t *opt, const double *dantr,
                      const double *dants, double phw, double *L, double *P,
                      double *Lc, double *Pc)
{
    char satid[8],*tstr=time_str(obs->time, 3);
    double freq[NFREQ]={0},C1,C2,C,cb[NFREQ]={0},pb[NFREQ]={0},mp_corr;
    double pbias[NFREQ];
    int i,ix=0,frq,frq2,bias_ix,sys=satsys(obs->sat,NULL),ssrcode=CODE_NONE,ant_idx;

    satno2id(obs->sat, satid);
    if (opt->ionocorr) {
        pppcorr_pbias(&nav->pppcorr, obs[0].time, nav, obs->sat, pbias);
    }
    for (i=0;i<opt->nf&&i<NFREQ;i++) {
        L[i]=P[i]=cb[i]=pb[i]=mp_corr=0.0;
        /* skip if low SNR or missing observations */
        freq[i]=sat2freq(obs->sat,obs->code[i],nav);

        if (freq[i]==0.0||obs->L[i]==0.0||obs->P[i]==0.0) continue;
        if (testsnr(0,0,azel[1],obs->SNR[i]*SNR_UNIT,&opt->snrmask)) continue;
        if (sys==SYS_BD2 && opt->bdsmp_corr) {
            mp_corr = bds_corr(obs->sat,obs->code[i],azel);
        }

        /* antenna index */
        ant_idx=freq_idx2ant_idx(satsys_bd2(obs->sat,NULL),i);

        /* antenna phase center and phase windup correction */
        L[i]=obs->L[i]*CLIGHT/freq[i]-dants[i]-dantr[i]-phw*CLIGHT/freq[i];
        P[i]=obs->P[i]       -dants[i]-dantr[i]-mp_corr;

        /* SSR cbias, pbias correction */
        switch(sys_sel(sys)) {
            case 0: ssrcode = mcssr_sel_biascode(sys, obs->code[i]); break; /* MADOCA */
            case 1: ssrcode = hcssr_sel_biascode(sys, obs->code[i]); break; /* Galileo HAS */
            case 2: ssrcode = bcssr_sel_biascode(sys, obs->code[i]); break; /* BeiDou B2b */
            break;
        }
        if (opt->sateph==EPHOPT_SSRAPC||opt->sateph==EPHOPT_SSRCOM) {
            /* MADOCAlib */
            if((cb[i]==0.0) && (ssrcode != CODE_NONE)) {
                if(nav->ssr[obs->sat-1].cbias[ssrcode-1]!=0.0) cb[i]=nav->ssr[obs->sat-1].cbias[ssrcode-1];
                if(nav->ssr[obs->sat-1].pbias[ssrcode-1]!=0.0) pb[i]=nav->ssr[obs->sat-1].pbias[ssrcode-1];
            }
            if(cb[i]!=0.0) {
                P[i]+=cb[i];
                trace(3,"corr_meas cbias %s %s obscode=%2d ssrcode=%2d cbias=%7.3f\n",
                      tstr,satid,obs->code[i],ssrcode,cb[i]);
            }
            if(pb[i]!=0.0) {
                /* Note, In reference IS-QZSS-MDC-001 sction 5.5.3.3,
                   it is also additive in code bias,
                   but for compatibility with conventional processing,
                   negative values are retained and subtracted. */
                L[i]-=pb[i];
                trace(3,"corr_meas pbias %s %s obscode=%2d ssrcode=%2d pbias=%7.3f\n",
                      tstr,satid,obs->code[i],ssrcode,pb[i]);
            }
            /* rtklib b34i */
            /* select SSR code correction based on code */
//            if (sys==SYS_GPS)
//                ix=(i==0?CODE_L1W-1:CODE_L2W-1);
//            else if (sys==SYS_GLO)
//                ix=(i==0?CODE_L1P-1:CODE_L2P-1);
//            else if (sys==SYS_GAL)
//                ix=(i==0?CODE_L1X-1:CODE_L7X-1);
//            /* apply SSR correction */
//            P[i]+=(nav->ssr[obs->sat-1].cbias[obs->code[i]-1]-nav->ssr[obs->sat-1].cbias[ix]);
        }
        else { /* apply code bias corrections from CNES OSB file */
            ix = osb2list(sys, obs->code[i]);
            searchosb(obs[0].time,nav,obs->sat,sys,obs->code[i],cb+i,pb+i);
            if (cb[i]!=0.0) {
                if (i==2) { /* L5 frequency compensation */
                    if (cb[0]==0.0||cb[1]==0.0) continue;
                    C =-SQR(freq[1])/(SQR(freq[0])-SQR(freq[1]));
                    P[i]+=(cb[0]-cb[2]-C*(cb[0]-cb[1]));
                }
                else {
                    P[i]-=cb[i];
                }
                trace(3,"corr_meas cbias %s %s obscode=%2d cbias=%7.3f\n",
                tstr,satid,obs->code[i],cb[i]);
            }
            if (pb[i]!=0.0&&opt->pbiasosb) {
                L[i]-=pb[i];
                trace(3,"corr_meas pbias (OSB) %s %s obscode=%2d pbias=%7.3f\n",
                        tstr,satid,obs->code[i],pb[i]);
            }
            else if (pbias[i]!=0.0&&opt->pbiascorr&&opt->ionocorr) {
                L[i]-=pbias[i];
                trace(3,"corr_meas pbias (Base) %s %s obscode=%2d pbias=%7.3f\n",
                        tstr,satid,obs->code[i],pbias[i]);
            }
        }
//        else {   /* apply code bias corrections from file */
//            if (sys==SYS_GAL&&(i==1||i==2)) frq=3-i;  /* GAL biases are L1/L5 */
//            else frq=i;  /* other biases are L1/L2 */
//            if (frq>=MAX_CODE_BIAS_FREQS) continue;  /* only 2 freqs per system supported in code bias table */
//            bias_ix=code2bias_ix(sys,obs->code[i]); /* look up bias index in table */
//            if (bias_ix>0) {  /*  0=ref code */
//                P[i]+=nav->cbias[obs->sat-1][frq][bias_ix-1]; /* code bias */
//            }
//        }
    }
    /* choose freqs for iono-free LC */
    *Lc=*Pc=0.0;
    frq2=L[1]==0?2:1;  /* if L[1]==0, try L[2] */
    if (freq[0]==0.0||freq[frq2]==0.0) return;
    C1= SQR(freq[0])/(SQR(freq[0])-SQR(freq[frq2]));
    C2=-SQR(freq[frq2])/(SQR(freq[0])-SQR(freq[frq2]));

//    for(i=0;i<opt->nf;i++) {
//        if (freq[i]==0.0||obs->L[i]==0.0||obs->P[i]==0.0) continue;
//        if(pb[i]!=0.0&&opt->mode!=PMODE_PPP_FIXED) {
//            /* Note, In reference IS-QZSS-MDC-001 sction 5.5.3.3,
//               it is also additive in code bias,
//               but for compatibility with conventional processing,
//               negative values are retained and subtracted. */
//            L[i]-=pb[i];
//            trace(3,"corr_meas pbias %s %s obscode=%2d ssrcode=%2d pbias=%7.3f\n",
//                  tstr,satid,obs->code[i],ssrcode,pb[i]);
//        }
//        if (opt->ionoopt==IONOOPT_IFLC) {
//            if (opt->sateph==EPHOPT_SSRAPC||opt->sateph==EPHOPT_SSRCOM) {
//                if(cb[i]!=0.0) {
//                    P[i]+=cb[i];
//                    trace(3,"corr_meas cbias %s %s obscode=%2d ssrcode=%2d cbias=%7.3f\n",
//                          tstr,satid,obs->code[i],ssrcode,cb[i]);
//                }
//            }
//            else if (opt->sateph==EPHOPT_PRECCOM||opt->sateph==EPHOPT_PREC) {
//                if (cb[i]!=0.0) {
//                    P[i]-=cb[i];
//                    trace(3,"corr_meas cbias %s %s obscode=%2d cbias=%7.3f\n",
//                          tstr,satid,obs->code[i],cb[i]);
//                }
//            }
//        }
//        else {
//            if (cb[0]!=0.0&&cb[1]!=0.0&&P[i]!=0.0) {
//                if (freq[0]==0.0||freq[1]==0.0) return;
//                switch (i) {
//                    case 0: C =-SQR(freq[1])/(SQR(freq[0])-SQR(freq[1]));
//                            P[i]+=C*(cb[0]-cb[1]); break;
//                    case 1: C = SQR(freq[0])/(SQR(freq[0])-SQR(freq[1]));
//                            P[i]-=C*(cb[0]-cb[1]); break;
//                    case 2: C =-SQR(freq[1])/(SQR(freq[0])-SQR(freq[1]));
//                            P[i]+=(cb[0]-cb[2]-C*(cb[0]-cb[1])); break;
//                }
//                trace(3,"corr_meas cbias %s %s obscode1=%2d obscode2=%2d cbias1=%7.3f cbias2=%7.3f\n",
//                      tstr,satid,obs->code[0],obs->code[1],cb[0],cb[1]);
//            }
//        }
//    }

    if (L[0]!=0.0&&L[frq2]!=0.0) *Lc=C1*L[0]+C2*L[frq2];
    if (P[0]!=0.0&&P[frq2]!=0.0) *Pc=C1*P[0]+C2*P[frq2];

}
/* detect cycle slip by LLI --------------------------------------------------*/
static void detslp_ll(rtk_t *rtk, const obsd_t *obs, int n)
{
    int i,j;
    char satid[4];
    trace(3,"detslp_ll: n=%d\n",n);

    /* Note, When using gcc, use constants to suppress
             -Wstringop-overflow warnings. */
    for (i=0;i<n&&i<MAXOBS;i++) for (j=0;j<rtk->opt.nf&&j<NFREQ;j++) {
        if (obs[i].L[j]==0.0||!(obs[i].LLI[j]&3)) continue;
        satno2id(obs[i].sat, satid);
        trace(3,"detslp_ll: slip detected %s sat=%2d f=%d\n",satid,obs[i].sat,j+1);

        rtk->ssat[obs[i].sat-1].slip[j]=1;
    }
}
/* detect cycle slip by geometry free phase jump -----------------------------*/
static void detslp_gf(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav)
{
    double g0,g1;
    int i,f;
    char satid[4];
    trace(3,"detslp_gf: n=%d\n",n);

    for (i=0;i<n&&i<MAXOBS;i++) {
        for (f=1;f<rtk->opt.nf&&f<NFREQ;f++) {
            if ((g1=gfmeas(obs+i,nav,f))==0.0) continue;

            g0=rtk->ssat[obs[i].sat-1].gf[f];
            rtk->ssat[obs[i].sat-1].gf[f]=g1;

            trace(4,"detslip_gf: sat=%2d f=%d gf0=%8.3f gf1=%8.3f\n",obs[i].sat,f+1,g0,g1);

            if (g0!=0.0&&fabs(g1-g0)>rtk->opt.thresslip) {
                satno2id(obs[i].sat, satid);
                trace(2,"detslip_gf: slip detected %s sat=%2d f=%d gf=%8.3f->%8.3f\n",
                      satid,obs[i].sat,f+1,g0,g1);

                rtk->ssat[obs[i].sat-1].slip[0]|=1;
                rtk->ssat[obs[i].sat-1].slip[f]|=1;
            }
        }
    }
}
/* detect slip by Melbourne-Wubbena linear combination jump ------------------*/
static void detslp_mw(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav)
{
    double w0,w1;
    int i,j;

    trace(4,"detslp_mw: n=%d\n",n);

    for (i=0;i<n&&i<MAXOBS;i++) {
        if ((w1=mwmeas(obs+i,nav))==0.0) continue;

        w0=rtk->ssat[obs[i].sat-1].mw[0];
        rtk->ssat[obs[i].sat-1].mw[0]=w1;

        trace(4,"detslip_mw: sat=%2d mw0=%8.3f mw1=%8.3f\n",obs[i].sat,w0,w1);

        if (w0!=0.0&&fabs(w1-w0)>THRES_MW_JUMP) {
            trace(3,"detslip_mw: slip detected sat=%2d mw=%8.3f->%8.3f\n",
                  obs[i].sat,w0,w1);

            for (j=0;j<rtk->opt.nf;j++) rtk->ssat[obs[i].sat-1].slip[j]|=1;
        }
    }
}
/* detect slip by TDCP-Doppler measurement -----------------------------------*/
static void detslp_tdcp(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav, const int f)
{
    prcopt_t *opt = &rtk->opt;
    int i,j,k,sat;
    double dt,curL,preL,curD,preD,freq;
    double lam,cs;

    if (pre_obsn==0) return;

    trace(4,"detslp_tdcp: n=%d\n",n);

    if ((dt=fabs(timediff(obs[0].time,pre_obs[0].time)))>TDCP_DOP_DTTOL) return;

    for (i=0;i<n;i++) {
        sat=obs[i].sat;
        for (j=0;j<pre_obsn;j++) {
            if (sat!=pre_obs[j].sat) continue;
            if (pre_obs[j].D[f]==0.0||pre_obs[j].L[f]==0.0) break;
            if (obs[i].D[f]==0.0||obs[i].L[f]==0.0) break;
            if (obs[i].code[f]!=pre_obs[j].code[f]) break;
            if (obs[i].code[f]==CODE_NONE||pre_obs[j].code[f]==CODE_NONE) break;
            if ((freq=sat2freq(sat,pre_obs[j].code[f],nav))==0.0) break;
            lam = CLIGHT/freq;

            /* carrier phase */
            curL = obs[i].L[f]*lam;
            preL = pre_obs[j].L[f]*lam;

            /* Doppler */
            curD = -obs[i].D[f]*lam;
            preD = -pre_obs[j].D[f]*lam;

            cs = (curL-preL)/dt-(curD+preD)/2;
            if (fabs(cs)>THRES_TDCP_CS) {
                rtk->ssat[obs[i].sat-1].slip[f]|=1;
                trace(3,"detslp_tdcp: slip detected sat=%2d tdcp-doppler=%8.3f\n",obs[i].sat,cs);
            }
            break;
        }
    }
}
/* detect cycle slip by ssr phase bias discontinuity indicator ---------------*/
static void detslp_ssr(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav)
{
    int discont0,discont1,ssrcode;
    int sys,i,j;
    char satid[4];
    trace(3,"detslp_ssr: n=%d\n",n);

    if (rtk->opt.sateph!=EPHOPT_SSRAPC && rtk->opt.sateph!=EPHOPT_SSRCOM) {
        return;
    }

    for (i=0;i<n&&i<MAXOBS;i++) {
        if (!nav->ssr[obs[i].sat-1].t0[5].time) continue;

        sys=satsys(obs[i].sat, NULL);

        /* detect slip by discontinuity indicator */
        for (j=0;j<rtk->opt.nf&&j<NFREQ;j++) {
            ssrcode = mcssr_sel_biascode(sys, obs[i].code[j]);
            if (ssrcode == CODE_NONE) continue;
            if (nav->ssr[obs[i].sat-1].pbias[ssrcode-1]==0.0) continue;

            discont0=rtk->ssat[obs[i].sat-1].discont[j];
            discont1=nav->ssr[obs[i].sat-1].discnt[ssrcode-1];
            rtk->ssat[obs[i].sat-1].discont[j]=discont1;

            if (discont0!=discont1) {
                satno2id(obs[i].sat, satid);
                trace(2,"detslp_ssr: discont detected sys=%2d %s sat=%2d f=%d code=%2d discont0=%d discont1=%d\n",
                      sys,satid,obs[i].sat,j+1,ssrcode,discont0,discont1);

                rtk->ssat[obs[i].sat-1].slip[j]|=1;
            }
        }
    }
}
/* Temporal update of Doppler velocity ---------------------------------------*/
static void udvel_ppp(rtk_t *rtk)
{
    double *F,*P,*FP,*x,*xp,pos[3],tt=0.0,Q[9]={0},Qv[9];
    int i,j,*ix,nx;
    /* generate valid state index */
    ix=imat(rtk->nx,1);
    for (i=nx=0;i<rtk->nx;i++) {
        if  (i<6||(rtk->x[i]!=0.0&&rtk->P[i+i*rtk->nx]>0.0)) ix[nx++]=i;
    }
    /* state transition of position/velocity */
    F=eye(nx); P=mat(nx,nx); FP=mat(nx,nx); x=mat(nx,1); xp=mat(nx,1);

    tt=rtk->tt;
    for (i=0;i<3;i++) {
        F[i+(i+3)*nx]=tt;
    }

    for (i=0;i<nx;i++) {
        x[i]=rtk->x[ix[i]];
        for (j=0;j<nx;j++) {
            P[i+j*nx]=rtk->P[ix[i]+ix[j]*rtk->nx];
        }
    }
    /* x=F*x, P=F*P*F+Q */
    matmul("NN",nx,1,nx,1.0,F,x,0.0,xp);
    matmul("NN",nx,nx,nx,1.0,F,P,0.0,FP);
    matmul("NT",nx,nx,nx,1.0,FP,F,0.0,P);

    for (i=0;i<nx;i++) {
        rtk->x[ix[i]]=xp[i];
        for (j=0;j<nx;j++) {
            rtk->P[ix[i]+ix[j]*rtk->nx]=P[i+j*nx];
        }
    }
    ecef2pos(rtk->x,pos);
    if (rtk->opt.prnadpt) {

    }
    else {
        /* process noise added to position */
        Q[0]=Q[4]=SQR(rtk->opt.prn[5])*fabs(tt)+0.333*SQR(rtk->opt.prn[8])*SQR(tt)*fabs(tt);
        Q[8]=SQR(rtk->opt.prn[6])*fabs(tt)+0.333*SQR(rtk->opt.prn[9])*SQR(tt)*fabs(tt);
        covecef(pos,Q,Qv);
        for (i=0;i<3;i++) for (j=0;j<3;j++) {
                rtk->P[i+j*rtk->nx]+=Qv[i+j*3];
        }

        /* process noise added to velocity */
        Q[0]=Q[4]=SQR(rtk->opt.prn[8])*fabs(tt);
        Q[8]=SQR(rtk->opt.prn[9])*fabs(tt);
        covecef(pos,Q,Qv);
        for (i=3;i<6;i++) for (j=3;j<6;j++) {
                rtk->P[i+j*rtk->nx]+=Qv[(i-3)+(j-3)*3];
        }

        /* process noise added to non-diagonal terms */
        Q[0]=Q[4]=0.5*SQR(rtk->opt.prn[8])*SQR(tt);
        Q[8]=0.5*SQR(rtk->opt.prn[9])*SQR(tt);
        covecef(pos,Q,Qv);
        for (i=3;i<6;i++) for (j=0;j<3;j++) {
                rtk->P[i+j*rtk->nx]+=Qv[(i-3)+j*3];
        }
        for (i=0;i<3;i++) for (j=3;j<6;j++) {
                rtk->P[i+j*rtk->nx]+=Qv[i+(j-3)*3];
        }
    }
    free(ix); free(F); free(P); free(FP); free(x); free(xp);
}
/* temporal update of position -----------------------------------------------*/
static void udpos_ppp(rtk_t *rtk)
{
    double *F,*P,*FP,*x,*xp,pos[3],Q[9]={0},Qv[9],var=0.0;
    int i,j,*ix,nx;

    trace(3,"udpos_ppp:\n");

    /* INS mode */
    if (rtk->opt.mode==PMODE_INS_TGNSS) return;

    /* fixed mode */
    if (rtk->opt.mode==PMODE_PPP_FIXED) {
        for (i=0;i<3;i++) initx(rtk,rtk->opt.ru[i],1E-8,i);
        return;
    }
    /* initialize position for first epoch */
    if (norm(rtk->x,3)<=0.0) {
        for (i=0;i<3;i++) initx(rtk,rtk->sol.rr[i],VAR_POS,i);
        if (rtk->opt.dynamics) {
            for (i=3;i<6;i++) initx(rtk,rtk->sol.rr[i],VAR_VEL,i);
            for (i=6;i<9;i++) initx(rtk,1E-6,VAR_ACC,i);
        }
        else if (rtk->opt.doppler_vel) {
            for (i=3;i<6;i++) initx(rtk,rtk->sol.rr[i],VAR_VEL,i);
        }
    }

    /* static ppp mode */
    if (rtk->opt.mode==PMODE_PPP_STATIC) {
        for (i=0;i<3;i++) {
            rtk->P[i*(1+rtk->nx)]+=SQR(rtk->opt.prn[5])*fabs(rtk->tt);
        }
        return;
    }
    /* kinematic mode without dynamics, with Doppler aiding */
    if (!rtk->opt.dynamics && rtk->opt.doppler_vel) {
        udvel_ppp(rtk);
        return;
    }
    /* kinmatic mode without dynamics */
    if (!rtk->opt.dynamics) {
        for (i=0;i<3;i++) {
            initx(rtk,rtk->sol.rr[i],VAR_POS,i);
        }
        return;
    }
    /* check variance of estimated position */
    for (i=0;i<3;i++) var+=rtk->P[i+i*rtk->nx];
    var/=3.0;

    if (var>VAR_POS) {
        /* reset position with large variance */
        for (i=0;i<3;i++) initx(rtk,rtk->sol.rr[i],VAR_POS,i);
        for (i=3;i<6;i++) initx(rtk,rtk->sol.rr[i],VAR_VEL,i);
        if (!rtk->opt.doppler_vel) {
            for (i=6;i<9;i++) initx(rtk,1E-6,VAR_ACC,i);
        }
        trace(2,"reset rtk position due to large variance: var=%.3f\n",var);
        return;
    }
    if (rtk->opt.doppler_vel) return;

    /* generate valid state index */
    ix=imat(rtk->nx,1);
    for (i=nx=0;i<rtk->nx;i++) {
        if  (i<9||(rtk->x[i]!=0.0&&rtk->P[i+i*rtk->nx]>0.0)) ix[nx++]=i;
    }
    /* state transition of position/velocity/acceleration */
    F=eye(nx); P=mat(nx,nx); FP=mat(nx,nx); x=mat(nx,1); xp=mat(nx,1);

    for (i=0;i<6;i++) {
        F[i+(i+3)*nx]=rtk->tt;
    }
    /* include accel terms if filter is converged */
    if (var<rtk->opt.thresar[1]) {
        for (i=0;i<3;i++) {
            F[i+(i+6)*nx]=SQR(rtk->tt)/2.0;
        }
    }
    else trace(3,"pos var too high for accel term: %.4f,%.4f\n", var,rtk->opt.thresar[1]);
    for (i=0;i<nx;i++) {
        x[i]=rtk->x[ix[i]];
        for (j=0;j<nx;j++) {
            P[i+j*nx]=rtk->P[ix[i]+ix[j]*rtk->nx];
        }
    }
    /* x=F*x, P=F*P*F+Q */
    matmul("NN",nx,1,nx,1.0,F,x,0.0,xp);
    matmul("NN",nx,nx,nx,1.0,F,P,0.0,FP);
    matmul("NT",nx,nx,nx,1.0,FP,F,0.0,P);

    for (i=0;i<nx;i++) {
        rtk->x[ix[i]]=xp[i];
        for (j=0;j<nx;j++) {
            rtk->P[ix[i]+ix[j]*rtk->nx]=P[i+j*nx];
        }
    }
    /* process noise added to only acceleration */
    Q[0]=Q[4]=SQR(rtk->opt.prn[3])*fabs(rtk->tt);
    Q[8]=SQR(rtk->opt.prn[4])*fabs(rtk->tt);
    ecef2pos(rtk->x,pos);
    covecef(pos,Q,Qv);
    for (i=0;i<3;i++) for (j=0;j<3;j++) {
            rtk->P[i+6+(j+6)*rtk->nx]+=Qv[i+j*3];
    }

    free(ix); free(F); free(P); free(FP); free(x); free(xp);
}
/* temporal update of clock --------------------------------------------------*/
static void udclk_ppp(rtk_t *rtk)
{
    prcopt_t *opt = &rtk->opt;
    double dtr,dtrr;
    int i,tc,irc,irr;

    trace(3,"udclk_ppp:\n");

    tc=opt->mode==PMODE_INS_TGNSS?1:0;
    /* initialize every epoch for clock (white noise) */
    for (i=0;i<NC(rtk->opt);i++) {
        if (rtk->opt.sateph==EPHOPT_PREC||rtk->opt.sateph==EPHOPT_PRECCOM) {
            /* time of prec ephemeris is based gpst */
            /* neglect receiver inter-system bias  */
            dtr=rtk->sol.dtr[0];
        }
        else {
            dtr=i==0?rtk->sol.dtr[0]:rtk->sol.dtr[0]+rtk->sol.dtr[i];
        }
        initx(rtk,CLIGHT*dtr,VAR_CLK,IC(i,&rtk->opt));
    }
}
/* temporal update of clock drift --------------------------------------------*/
static void udclkr_ppp(rtk_t *rtk)
{
    prcopt_t *opt = &rtk->opt;
    double dtrr;

    trace(3, "udclkdr_ppp:\n");
    dtrr = rtk->sol.dtrr; /* initialize using gnss solution regardless of coupling system  */
    initx(rtk,CLIGHT*dtrr,VAR_CLKR,ICd(&rtk->opt));
}
/* temporal update of tropospheric parameters --------------------------------*/
static void udtrop_ppp(rtk_t *rtk)
{
    prcopt_t *opt = &rtk->opt;
    double pos[3],azel[]={0.0,PI/2.0},ztd,var;
    int i=IT(&rtk->opt),j;

    trace(3,"udtrop_ppp:\n");

    if (rtk->x[i]==0.0) {
        ecef2pos(rtk->sol.rr,pos);
        ztd=sbstropcorr(rtk->sol.time,pos,azel,&var);
        initx(rtk,ztd,var,i);

        if (rtk->opt.tropopt>=TROPOPT_ESTG) {
            for (j=i+1;j<i+3;j++) initx(rtk,1E-6,VAR_GRA,j);
        }
    }
    else {
        rtk->P[i+i*rtk->nx]+=SQR(rtk->opt.prn[2])*fabs(rtk->tt);
        if (rtk->opt.tropopt>=TROPOPT_ESTG) {
            for (j=i+1;j<i+3;j++) {
                rtk->P[j+j*rtk->nx]+=SQR(rtk->opt.prn[2]*0.1)*fabs(rtk->tt);
            }
        }
    }
}
/* temporal update of ionospheric parameters ---------------------------------*/
static void udiono_ppp(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav)
{
    prcopt_t *opt = &rtk->opt;
    double freq1,freq2,ion,sinel,pos[3],*azel,fact,qi,ki;
    double *x,*F,*FP,*P;
    char *p;
    int i,j,f2,gap_resion=GAP_RESION,sat,*ix,nx,ni;

    trace(3,"udiono_ppp:\n");

    if ((p=strstr(rtk->opt.pppopt,"-GAP_RESION="))) {
        sscanf(p,"-GAP_RESION=%d",&gap_resion);
    }
    /* reset ionosphere delay estimate if outage too long */
    for (i=0;i<MAXSAT;i++) {
        j=II(i+1,&rtk->opt);
        if (rtk->x[j]!=0.0&&(int)rtk->ssat[i].outc[0]>gap_resion) {
            rtk->x[j]=0.0;
        }
    }

    for (i=0;i<n;i++) {
        sat=obs[i].sat;
        j=II(sat,&rtk->opt);
        /* Need to check */
        if (rtk->x[j]==0.0) {
            /* initialize ionosphere delay estimates if zero */
            f2=seliflc(rtk->opt.nf,satsys(sat,NULL));
            freq1=sat2freq(sat,obs[i].code[0],nav);
            freq2=sat2freq(sat,obs[i].code[f2],nav);
            if (obs[i].P[0]==0.0||obs[i].P[f2]==0.0||freq1==0.0||freq2==0.0) {
                continue;
            }
            /* use pseudorange difference adjusted by freq for initial estimate */
            ion=(obs[i].P[0]-obs[i].P[f2])/(SQR(FREQL1/freq1)-SQR(FREQL1/freq2));
            ecef2pos(rtk->sol.rr,pos);
            azel=rtk->ssat[sat-1].azel;
            /* adjust delay estimate by path length */
//            ion/=ionmapf(pos,azel);
            initx(rtk,ion,VAR_IONO,j);
            trace(4,"ion init: sat=%d ion=%.4f\n",sat,ion);
        }
        else {
            sinel=sin(MAX(rtk->ssat[sat-1].azel[1],5.0*D2R));
            fact = cos(MAX(rtk->ssat[sat-1].azel[1],5.0*D2R));
            if (rtk->opt.ionoopt==IONOOPT_EST_ADPT) {
                if (rtk->Q[j+j*rtk->nx]==0.0) {
                    rtk->Q[j+j*rtk->nx]=SQR(rtk->opt.prn[1]*fact);
                }
                else {
                    if (rtk->Q[j+j*rtk->nx]>SQR(rtk->opt.prn[7])) {
                        rtk->Q[j+j*rtk->nx]=SQR(rtk->opt.prn[7]);
                    }
                    else if (rtk->Q[j+j*rtk->nx]<SQR(rtk->opt.prn[1])) {
                        rtk->Q[j+j*rtk->nx]=SQR(rtk->opt.prn[1]);
                    }
                }
                qi=rtk->Q[j+j*rtk->nx];
            }
            else {
                qi=SQR(rtk->opt.prn[1]*fact);
                rtk->Q[j+j*rtk->nx]=qi;
            }
            /* update variance of delay state */
            (rtk->P[j+j*rtk->nx]+=SQR(rtk->opt.prn[1]/sinel)*fabs(rtk->tt));
//            rtk->P[j+j*rtk->nx]+=qi*fabs(rtk->tt);
        }
    }
}
/* temporal update of L5-receiver-dcb parameters -----------------------------*/
static void udifb_ppp(rtk_t *rtk)
{
    prcopt_t *opt = &rtk->opt;
    int i,j;
    trace(3,"udifb_ppp:\n");

    /* 3rd-freqency-receiver-bias */
    for (i=0;i<N3(&rtk->opt);i++) {
        j=I3(i,&rtk->opt);

        if (rtk->x[j]==0.0) {
            initx(rtk,1e-6,VAR_IFB,j);
        }
        else {
            /* add process noise */
            rtk->P[j+j*rtk->nx]+=SQR(rtk->opt.prn[10])*fabs(rtk->tt);
        }
    }

    /* 4th-freqency-receiver-bias */
    for (i=0;i<N4(&rtk->opt);i++) {
        j=I4(i,&rtk->opt);

        if (rtk->x[j]==0.0) {
            initx(rtk,1e-6,VAR_IFB,j);
        }
        else {
            /* add process noise */
            rtk->P[j+j*rtk->nx]+=SQR(rtk->opt.prn[10])*fabs(rtk->tt);
        }
    }
}
/* temporal update of phase biases -------------------------------------------*/
static void udbias_ppp(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav)
{
    prcopt_t *opt = &rtk->opt;
    double L[NFREQ],P[NFREQ],Lc,Pc,bias[MAXOBS],offset=0.0,pos[3]={0};
    double freq1,freq2,lam=1.0,ion,dantr[NFREQPCV]={0},dants[NFREQPCV]={0},var,var_lc,sig;
    int i,j,k,f,sat,slip[MAXOBS]={0},clk_jump=0;
    int ambopt = (rtk->opt.ambopt==AMBOPT_CYC?1:0);

    trace(3,"udbias  : n=%d\n",n);

    /* handle day-boundary clock jump */
    if (rtk->opt.posopt[5]) {
        clk_jump=ROUND(time2gpst(obs[0].time,NULL)*10)%864000==0;
    }
    for (i=0;i<MAXSAT;i++) for (j=0;j<rtk->opt.nf;j++) {
        rtk->ssat[i].slip[j]=0;
    }
    /* detect cycle slip by LLI */
    detslp_ll(rtk,obs,n);

    /* detect cycle slip by geometry-free phase jump */
    detslp_gf(rtk,obs,n,nav);

    /* detect slip by Melbourne-Wubbena linear combination jump */
    detslp_mw(rtk,obs,n,nav);

    /* detect cycle slip by ssr */
    detslp_ssr(rtk,obs,n,nav);

    /* detect cycle slip by TDCP and Doppler measurement */
    for (i=0;i<opt->nf;i++) {
        detslp_tdcp(rtk,obs,n,nav,i);
    }

    ecef2pos(rtk->sol.rr,pos);

    for (f=0;f<NF(&rtk->opt);f++) {

        /* reset phase-bias if expire obs outage counter */
        for (i=0;i<MAXSAT;i++) {
            if (++rtk->ssat[i].outc[f]>(uint32_t)rtk->opt.maxout||
                rtk->opt.modear==ARMODE_INST||clk_jump) {
                initx(rtk,0.0,0.0,IB(i+1,f,&rtk->opt));
            }
        }
        for (i=k=0;i<n&&i<MAXOBS;i++) {
            sat=obs[i].sat;
            j=IB(sat,f,&rtk->opt); /* f=0: N1, f=1: N_WL, f=2: N_EWL */
            corr_meas(obs+i,nav,rtk->ssat[sat-1].azel,&rtk->opt,dantr,dants,
                      0.0,L,P,&Lc,&Pc);

            bias[i]=0.0;

            if (rtk->opt.ionoopt==IONOOPT_IFLC) {
                bias[i]=Lc-Pc;
                slip[i]=rtk->ssat[sat-1].slip[0]||rtk->ssat[sat-1].slip[1];
            }
            else if (L[f]!=0.0&&P[f]!=0.0) {
                freq1=sat2freq(sat,obs[i].code[0],nav);
                freq2=sat2freq(sat,obs[i].code[f],nav);
                slip[i]=rtk->ssat[sat-1].slip[f];
                if (f==0||obs[i].P[0]==0.0||obs[i].P[f]==0.0||freq1==0.0||freq2==0.0) {
                    if (rtk->opt.ionoopt==IONOOPT_EST||rtk->opt.ionoopt==IONOOPT_EST_ADPT) {
                        ion=rtk->x[II(sat,opt)];
                    }
                    else {
                        ion=0;
                    }
                }
                else {
                    ion=(obs[i].P[0]-obs[i].P[f])/(1.0-SQR(freq1/freq2));
                }
                bias[i]=L[f]-P[f]+2.0*ion*SQR(freq1/freq2); /* N1 */
                if (ambopt) {
                    bias[i]=0.0;
                    if (f>0&&(obs[i].P[0]==0.0||obs[i].P[f]==0.0||obs[i].L[0]==0.0||obs[i].L[f]==0.0)) continue;
                    switch (f) {
                        case 0: bias[i]=L[f]-P[f]+2.0*ion*SQR(freq1/freq2);
                            lam=CLIGHT/freq1; break;
                        case 1: bias[i]=L_LC(1,-1,0,sat,obs[i].code,nav,L)-P_LC(1,1,0,sat,obs[i].code,nav,P);
                            lam=lam_LC(-1,1,0,sat,obs[i].code,nav); break; /* N_WL */
                        case 2: bias[i]=L_LC(0,1,-1,sat,obs[i].code,nav,L)-P_LC(0,1,1,sat,obs[i].code,nav,P);
                            lam=lam_LC(0,1,-1,sat,obs[i].code,nav); break; /* N_EWL */
                    }
                }
            }
            if (rtk->x[j]==0.0||slip[i]||bias[i]==0.0) continue;

            offset+=bias[i]-rtk->x[j]*(ambopt?lam:1.0); /* meter, cycle*lam=meter */
            k++;
        }

        if (!ambopt) {
            /* correct phase-code jump to ensure phase-code coherence */
            if (k>=2&&fabs(offset/k)>0.0005*CLIGHT) {
                for (i=0;i<MAXSAT;i++) {
                    j=IB(i+1,f,&rtk->opt);
                    if (rtk->x[j]!=0.0) rtk->x[j]+=offset/k;
                }
                trace(2,"phase-code jump corrected: %s n=%2d dt=%12.9fs\n",
                      time_str(rtk->sol.time,0),k,offset/k/CLIGHT);
            }
        }

        for (i=0;i<n&&i<MAXOBS;i++) {
            sat=obs[i].sat;
            j=IB(sat,f,&rtk->opt);
            freq2=sat2freq(sat,obs[i].code[f],nav);
            sig=sqrt(SQR(rtk->opt.err[1])+SQR(rtk->opt.err[2]/sin(rtk->ssat[sat-1].azel[1])));
            if (ambopt) {
                switch (f) {
                    case 0: lam=CLIGHT/freq2;                       /* N1 */
                            var_lc=VAR_BIAS_CYC; break;
                    case 1: lam=lam_LC(-1,1,0,sat,obs[i].code,nav); /* N_WL */
                            var_lc= var_LC(1,1,0,sig*rtk->opt.eratio[0])/SQR(lam); break;
                    case 2: lam=lam_LC(0,1,-1,sat,obs[i].code,nav); /* N_EWL */
                            var_lc= var_LC(0,1,1,sig*rtk->opt.eratio[0])/SQR(lam); break;
                }
            }
            (rtk->P[j+j*rtk->nx]+=SQR(rtk->opt.prn[0])*fabs(rtk->tt));

            if (ambopt) rtk->P[j+j*rtk->nx]/=SQR(lam);
            if (bias[i]==0.0||freq2==0.0||(rtk->x[j])!=0.0&&!slip[i]) continue;

            /* reinitialize phase-bias if detecting cycle slip */
            initx(rtk,bias[i]/(ambopt?lam:1.0),ambopt?VAR_BIAS_CYC:VAR_BIAS,IB(sat,f,&rtk->opt)); /* f=1: N1, f=2: N_WL, f=3: N_EWL */

            /* reset fix flags */
            for (k=0;k<MAXSAT;k++) rtk->ambc[sat-1].flags[k]=0;

            trace(3,"udbias_ppp: sat=%2d bias=%.3f\n",sat,bias[i]);
        }
    }
}
/* temporal update of states --------------------------------------------------*/
static void udstate_ppp(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav)
{
    trace(3,"udstate_ppp: n=%d\n",n);

    /* temporal update of position */
    udpos_ppp(rtk);

    /* temporal update of clock */
    udclk_ppp(rtk);

    /* temporal update of clock drift */
    if (rtk->opt.doppler_vel) {
        udclkr_ppp(rtk);
    }

    /* temporal update of tropospheric parameters */
    if (rtk->opt.tropopt==TROPOPT_EST||rtk->opt.tropopt==TROPOPT_ESTG) {
        udtrop_ppp(rtk);
    }
    /* temporal update of ionospheric parameters */
    if (rtk->opt.ionoopt==IONOOPT_EST||rtk->opt.ionoopt==IONOOPT_EST_ADPT) {
        udiono_ppp(rtk,obs,n,nav);
    }
    /* temporal update of L5-receiver-dcb parameters */
    if (rtk->opt.nf>=3) {
        udifb_ppp(rtk);
    }
    /* temporal update of phase-bias */
    udbias_ppp(rtk,obs,n,nav);
}
/* update previous observations ----------------------------------------------*/
static void update_obs(const rtk_t *rtk, const obsd_t *obs, const nav_t *nav, int n)
{
    const prcopt_t *opt=&rtk->opt;
    int i,j,k,sat,idt;
    double r,lam,freq,e[3],rr[3]={0.0};
    double vs[3],vr[3],rate,v_res,*x;

    for (i=0;i<3;i++) {
        rr[i]=rtk->sol.rr[i];
        vr[i]=rtk->sol.rr[i+3];
        pre_rr[i]=rtk->sol.rr[i];
    }

    idt = IC(0,opt);
    x   = rtk->x;

    pre_cdtr[0]=x[idt];         /* GPS */
    pre_cdtr[1]=x[idt+1];       /* GLO-GPS */
    pre_cdtr[2]=x[idt+2];       /* GAL-GPS */
    pre_cdtr[3]=x[idt+3];       /* BDS-GPS */

    pre_obsn=0;
    for (i=j=0;i<n&&j<MAXOBS*2;i++) {
        pre_obs[j] = obs[i];
        j++;
        pre_obsn++;
    }
}
/* satellite antenna phase center variation ----------------------------------*/
static void satantpcv(const double *rs, const double *rr, const pcv_t *pcv,
                      double *dant)
{
    double ru[3],rz[3],eu[3],ez[3],nadir,cosa;
    int i;

    for (i=0;i<3;i++) {
        ru[i]=rr[i]-rs[i];
        rz[i]=-rs[i];
    }
    if (!normv3(ru,eu)||!normv3(rz,ez)) return;

    cosa=dot(eu,ez,3);
    cosa=cosa<-1.0?-1.0:(cosa>1.0?1.0:cosa);
    nadir=acos(cosa);

    antmodel_s(pcv,nadir,dant);
}
/* precise tropospheric model ------------------------------------------------*/
static double trop_model_prec(gtime_t time, const double *pos,
                              const double *azel, const double *x, double *dtdx,
                              double *var)
{
    const double zazel[]={0.0,PI/2.0};
    double zhd,m_h,m_w,cotz,grad_n,grad_e;

    /* zenith hydrostatic delay */
    zhd=tropmodel(time,pos,zazel,0.0);

    /* mapping function */
    m_h=tropmapf(time,pos,azel,&m_w);

    if (azel[1]>0.0) {

        /* m_w=m_0+m_0*cot(el)*(Gn*cos(az)+Ge*sin(az)): ref [6] */
        cotz=1.0/tan(azel[1]);
        grad_n=m_w*cotz*cos(azel[0]);
        grad_e=m_w*cotz*sin(azel[0]);
        m_w+=grad_n*x[1]+grad_e*x[2];
        dtdx[1]=grad_n*(x[0]-zhd);
        dtdx[2]=grad_e*(x[0]-zhd);
    }
    dtdx[0]=m_w;
    *var=SQR(0.01);
    return m_h*zhd+m_w*(x[0]-zhd);
}
/* tropospheric model ---------------------------------------------------------*/
static int model_trop(gtime_t time, const double *pos, const double *azel,
                      const prcopt_t *opt, const double *x, double *dtdx,
                      const nav_t *nav, double *dtrp, double *var)
{
    double trp[3]={0};
    int it;

    if (opt->tropopt==TROPOPT_SAAS) {
        *dtrp=tropmodel(time,pos,azel,REL_HUMI);
        *var=SQR(ERR_SAAS);
        return 1;
    }
    if (opt->tropopt==TROPOPT_SBAS) {
        *dtrp=sbstropcorr(time,pos,azel,var);
        return 1;
    }
    if (opt->tropopt==TROPOPT_EST||opt->tropopt==TROPOPT_ESTG) {
        it=IT(opt);
        matcpy(trp,x+it,opt->tropopt==TROPOPT_EST?1:3,1);
        *dtrp=trop_model_prec(time,pos,azel,trp,dtdx,var);
        return 1;
    }
    return 0;
}
/* ionospheric model ---------------------------------------------------------*/
static int model_iono(gtime_t time, const double *pos, const double *azel,
                      const prcopt_t *opt, int sat, const double *x,
                      const nav_t *nav, double *dion, double *var)
{
    int ii;

    if (opt->ionoopt==IONOOPT_SBAS) {
        return sbsioncorr(time,nav,pos,azel,dion,var);
    }
    if (opt->ionoopt==IONOOPT_TEC) {
        return iontec(time,nav,pos,azel,1,dion,var);
    }
    if (opt->ionoopt==IONOOPT_BRDC) {
        *dion=ionmodel(time,nav->ion_gps,pos,azel);
        *var=SQR(*dion*ERR_BRDCI);
        return 1;
    }
    if (opt->ionoopt==IONOOPT_EST||opt->ionoopt==IONOOPT_EST_ADPT) {
        ii=II(sat,opt);
        *dion=x[ii];
        *var=0.0;
        return 1;
    }
    if (opt->ionoopt==IONOOPT_IFLC) {
        *dion=*var=0.0;
        return 1;
    }
    return 0;
}
/* jacobians of undifferenced phase/code by ins position----------------------*/
/* e for input, uddp for output */
static void jacob_ud_dp(const double *e,double *uddp)
{
    uddp[0]=e[0];
    uddp[1]=e[1];
    uddp[2]=e[2];
}
/* search available satellite ------------------------------------------------*/
static int search_vsat(const int sat, const int *vflg, const int nv)
{
    int i,vsat,flag=0;
    for (i=0;i<nv;i++) {
        vsat = (vflg[i]>>8) & 0xFF;
        if (vsat==sat) {
            flag = 1;
            break;
        }
    }
    return flag;
}
/* constraint to Doppler velocity --------------------------------------------*/
static int const_vel(int post,const obsd_t *obs, int n, int *exc,
                     const nav_t *nav, const double *x, const double *rs, const double *dts,
                     double *rr, const double *azel, rtk_t *rtk, double *v, double *H,
                     double *var, int *vflg, const int *vsat, const int vn)
{
    gtime_t time=obs[0].time;
    const prcopt_t *opt = &rtk->opt;
    const int code=MEAS_DOPP,frq=0; /* for vflg */
    double r,e[3],freq, re[3];
    double vs[3], vr[3], rate, sig, cdtrr; /* satellite velocity relative to receiver */
    double ve[MAXOBS*2*NFREQ]={0},vmax=0;
    double dopbg[3],dopsg[3],dopda[3],dopdl[3],dopdv[3],dopdp[3]; /* INS partial derivatives */
    int i,j,k,sat,sys,nx,nv=0;
    int ne=0,obsi[MAXOBS*2*NFREQ]={0},frqi[MAXOBS*2*NFREQ],maxobs,maxfrq,rej;
    char str[32];

    time2str(time,str,2);
    nx=rtk->nx;

    for (i=0;i<3;i++) vr[i] = x[i+3];
    cdtrr = x[ICd(opt)];

    for (i=0;i<n;i++) {
        sat = obs[i].sat;
        if ((r=geodist(rs+i*6,rr,e))<=0.0) continue;
        if (exc[i]||obs[i].D[0]==0.0) continue;
        if ((freq=sat2freq(sat,obs[i].code[0],nav))==0.0) continue;
        if (!(sys=satsys(sat,NULL))) continue;
        if ((post||rtk->wsse_flg)&&opt->fdeopt>=FDEOPT_CODE_NIS&&!rtk->ssat[sat-1].fsat[frq]) continue;
        /* Doppler aiding for velocity estimation */
        if (search_vsat(sat,vsat,vn)) {
            if (H) {
                for (k=0;k<nx;k++) H[k+nx*nv]=0.0;
                H[(IV(opt)+0)+nx*nv]=-e[0];
                H[(IV(opt)+1)+nx*nv]=-e[1];
                H[(IV(opt)+2)+nx*nv]=-e[2];
                H[(ICd(opt))+nx*nv]= 1.0; /* receiver clock drift */
            }

            /* Doppler residual */
            for (k=0;k<3;k++) vs[k]=rs[k+3+i*6]-vr[k]; /* satellite velocity relative to receiver in ECEF */

            /* range rate with earth rotation correction */
            rate=dot(vs,e,3)+OMGE/CLIGHT*(rs[4+i*6]*rr[0]+rs[1+i*6]*vr[0]-
                                                rs[3+i*6]*rr[1]-rs[  i*6]*vr[1]);

            /* range rate residual (m/s) */
            double res=-obs[i].D[0]*CLIGHT/freq-(rate+cdtrr-CLIGHT*dts[1+i*2]);
            if (v) v[nv]=res;

            /* variance */
            var[nv]=varerr(obs[i].sat,sys,azel[1+i*2],
                           SNR_UNIT*rtk->ssat[sat-1].snr_rover[0],
                           0,opt,obs+i)*400.0;

            trace(3,"%s sat=%2d %s%d res=%9.4f sig=%9.4f el=%4.1f\n",str,sat,
                  "D",1,res,sqrt(var[nv]),azel[1+i*2]*R2D);

            /* outlier detection */
            if (!post&&fabs(res)>THRES_DOPINNO) {
                trace(2,"outlier (%d) rejected %s sat=%2d %s%d res=%9.4f el=%4.1f\n",
                      post,str,sat,"D",1,res,azel[1+i*2]*R2D);
                continue;
            }
            if (post&&fabs(res)>sqrt(var[nv])*THRES_REJECT) {
                obsi[ne]=i; frqi[ne]=0; ve[ne]=res; ne++;
                continue;
            }
            rtk->ssat[sat-1].resd[0][post?1:0]=res; /* Doppler residual */
            vflg[nv]=(sat<<8)|(code<<4)|frq; /* code=2,frq=0 */
            rtk->nb[code]++;
            nv++;
        }
    }
    /* reject satellite with large and max post-fit residual */
    if (post&&ne>0) {
        vmax=ve[0]; maxobs=obsi[0]; maxfrq=frqi[0]; rej=0;
        for (j=1;j<ne;j++) {
            if (fabs(vmax)>=fabs(ve[j])) continue;
            vmax=ve[j]; maxobs=obsi[j]; maxfrq=frqi[j]; rej=j;
        }
        sat=obs[maxobs].sat;
        trace(2,"outlier (%d) rejected %s sat=%2d %s%d res=%9.4f el=%4.1f\n",
              post,str,sat,"D",1,vmax,azel[1+maxobs*2]*R2D);
        exc[maxobs]=1; ve[rej]=0;
    }

    return nv>=4?nv:0;
}
/* constraint to local correction --------------------------------------------*/
static int const_corr(const obsd_t *obs, int n, const int *exc,
                      const nav_t *nav, const double *x, const double *pos,
                      const double *azel, rtk_t *rtk, double *v, double *H,
                      double *var, int *vflg, double *Rcorr, const int *vsat, const int vn)
{
    gtime_t time=obs[0].time;
    const prcopt_t *opt = &rtk->opt;
    const double zazel[]={0.0,PI/2.0};
    const int frq=0;
    double trop[3],std_trop[3],iono[MAXSAT],std_iono[MAXSAT],vart;
    double sta_trop[1]={0.0}, sta_iono[MAXSAT], dtrp=0.0, dion[2]={0.0};
    int i,j,k,l,m,sat=0,sat_ref,sys,nv=0,ix_ref=0,tc,nx,code;
    double el[MAXSAT]={0};
    double *P,*HP,*R;
    char str[32];

    time2str(obs[0].time,str,2);
    tc=opt->mode==PMODE_INS_TGNSS?1:0;
    nx=rtk->nx;

    P=zeros(nx,nx);
    /* constraint to external troposphere correction */
    if ((rtk->opt.tropopt==TROPOPT_EST||rtk->opt.tropopt==TROPOPT_ESTG)&&
        pppcorr_trop(&nav->pppcorr,time,pos,trop,std_trop,sta_trop)) {
        code = MEAS_TROP;
        for (i=0;i<(rtk->opt.tropopt==TROPOPT_EST?1:3);i++) {
            j=(IT(&rtk->opt)+i);
            if (std_trop[i]==0.0||x[j]==0.0) continue;
            v[nv]=trop[i]-x[j];
            if (nav->pppcorr.nsta==1&&sta_trop[0]!=0.0) {
                /* compensation for single station */
                dtrp  = sbstropcorr(time,pos,zazel,&vart); /* rover trop */
                v[nv]-= (sta_trop[0]-dtrp);
            }
            for (k=0;k<nx;k++) H[k+nv*nx]=k==j?1.0:0.0;
            var[nv]=SQR(std_trop[i]);
            P[j+j*nx]=var[nv];
            trace(3,"%s trop [%d] res=%9.4f sig=%9.4f\n",str,i,
                  v[nv],sqrt(var[nv]));
            vflg[nv]=(sat<<8)|(code<<4)|frq;
            nv++;
        }
    }

    /* constraint to external ionosphere correction */
    for (i=0;i<n;i++) el[obs[i].sat-1]=azel[i*2+1];
    if (rtk->opt.ionoopt&&pppcorr_stec(&nav->pppcorr,time,pos,iono,std_iono,nav->ion_gps,sta_iono)) {
        code = MEAS_IONO;
        /* find reference satellite */
        for (m=0;m<4;m++) { /* m=0:gps/qzs/sbs,1:glo,2:gal,3:bds */
            for (i=-1,l=0;l<n;l++) {
                sat = obs[l].sat;
                sys = satsys(sat,NULL);
                j=II(sat,&rtk->opt);
                if (!test_sys(sys,m,rtk->opt.qzsmodear)) continue;
                if (exc[l]||iono[sat-1]==0.0||x[j]==0.0) continue;
                if (!search_vsat(sat,vsat,vn)) continue;
                if (i<0||azel[1+l*2]>=azel[1+i*2]) i=l;
            }
            if (i<0) continue;

            sat_ref = obs[i].sat;
            ix_ref  = i;
            l=II(sat_ref,&rtk->opt);
            for (i=0;i<n;i++) {
                sat = obs[i].sat;
                sys = satsys(sat,NULL);
                j=II(sat,&rtk->opt);
                if (!test_sys(sys,m,rtk->opt.qzsmodear)) continue;
                if (obs[i].sat==sat_ref) {
                    P[j+j*nx]=SQR(std_iono[sat_ref-1]);
                    continue;
                }
                if (exc[i]||iono[sat-1]==0.0||x[j]==0.0) continue;
                if (!search_vsat(sat,vsat,vn)) continue;

                v[nv]=(iono[sat-1]-iono[sat_ref-1])-(x[j]-x[l]); /* SDBS */
                /* compensation for single station */
                if (nav->pppcorr.nsta==1&&sta_iono[sat-1]!=0.0&&sta_iono[sat_ref-1]!=0.0) {
                    dion[0] = ionmodel(time,nav->ion_gps,pos,azel+2*i);         /* rover sat */
                    dion[1] = ionmodel(time,nav->ion_gps,pos,azel+2*ix_ref);    /* rover reference */
                    v[nv]  -= (sta_iono[sat-1]-dion[0]) + (sta_iono[sat_ref-1]-dion[1]);
                }
                for (k=0;k<nx;k++) H[k+nv*nx]=k==j?1.0:0.0;
                H[l+nv*nx]=-1.0;
                var[nv]=SQR(std_iono[sat-1]);
                P[j+j*nx]=var[nv];
                trace(3,"%s stec sat=%2d res=%9.4f sig=%9.4f el=%4.1f\n",str,sat,
                      v[nv],sqrt(var[nv]),el[sat-1]*R2D);
                vflg[nv]=(sat<<8)|(code<<4)|frq;
                nv++;
            }
        }
    }
    /* R=D'*var*D */
    HP = mat(nv,nx); R = mat(nv,nv);
    matmul("TN",nv,nx,nx,1.0,H,P,0.0,HP);
    matmul("NN",nv,nv,nx,1.0,HP,H,0.0,R);
    matcpy(Rcorr,R,nv,nv);

    trace(3,"%s local nv=%d\n",str,nv);
    free(P); free(HP); free(R);
    return nv;
}
/* satellite clock bias correction using IF combination ----------------- */
static double corr_clk(const obsd_t *obs, const nav_t *nav, const double *dts,
                       const prcopt_t *opt, int code1, int code2)
{
    double C1,C2,cb1=0.0,cb2=0.0,f1,f2,dts_=*dts;
    int i,ix1=0,ix2=0,frq,bias_ix,sys=satsys(obs->sat,NULL),ssrcode1=CODE_NONE,ssrcode2=CODE_NONE;
    osb_t *osb_ptr = (osb_t *)malloc(sizeof(osb_t)); /* for rover and base */

    f1   = sat2freq(obs->sat, code1, nav);
    f2   = sat2freq(obs->sat, code2, nav);
    if (f1!=0.0&&f2!=0.0&&code1!=CODE_NONE&&code2!=CODE_NONE) {
        C1   =  SQR(f1) / (SQR(f1) - SQR(f2));
        C2   = -SQR(f2) / (SQR(f1) - SQR(f2));
    }
    else {
        free(osb_ptr);
        return dts_;
    }

    if (opt->sateph==EPHOPT_SSRAPC||opt->sateph==EPHOPT_PRECCOM) {
        /* SSR cbias (code 1) correction */
        switch(sys_sel(sys)) {
            case 0: ssrcode1 = mcssr_sel_biascode(sys, code1); /* MADOCA */
                ssrcode2 = mcssr_sel_biascode(sys, code2); break;
            case 1: ssrcode1 = hcssr_sel_biascode(sys, code1); /* Galileo HAS */
                ssrcode2 = hcssr_sel_biascode(sys, code2); break;
            case 2: ssrcode1 = bcssr_sel_biascode(sys, code1); /* BeiDou B2b */
                ssrcode2 = bcssr_sel_biascode(sys, code2); break;
                break;
        }
        if (ssrcode1 != CODE_NONE && ssrcode2 != CODE_NONE) {
            if(nav->ssr[obs->sat-1].cbias[ssrcode1-1]!=0.0) cb1=nav->ssr[obs->sat-1].cbias[ssrcode1-1];
            if(nav->ssr[obs->sat-1].cbias[ssrcode2-1]!=0.0) cb2=nav->ssr[obs->sat-1].cbias[ssrcode2-1];
            if (cb1==0||cb2==0) return dts_;
            else {
                dts_ = *dts + (C1 * cb1 + C2 * cb2) / CLIGHT;
            }
        }
    }
    else {
        ix1 = osb2list(sys, code1);
        ix2 = osb2list(sys, code2);
        if (ix1>=0&&ix2>=0/*&&searchosb(obs[0].time,nav,osb_ptr)*/) {
            if (osb_ptr->c_osb[obs->sat-1][ix1]!=0.0) cb1 = osb_ptr->c_osb[obs->sat-1][ix1];
            if (osb_ptr->c_osb[obs->sat-1][ix2]!=0.0) cb2 = osb_ptr->c_osb[obs->sat-1][ix2];
            if (cb1==0||cb2==0) {
                free(osb_ptr); return dts_;
            }
            else {
                dts_ = *dts + (C1 * cb1 + C2 * cb2) / CLIGHT;
            }
        }
    }
    free(osb_ptr);
    return dts_;
}
static int antix(const double freq, int sys)
{
    int ix = -1;
    if (sys==SYS_GPS||sys==SYS_QZS) {
        if (freq==FREQL1)           ix = 0;
        else if (freq==FREQL2)      ix = 1;
        else if (freq==FREQL5)      ix = 2;
    }
    else if (sys==SYS_GAL) {
        if (freq==FREQL1)           ix = 0;
        else if (freq==FREQE5b)     ix = 1;
        else if (freq==FREQL5)      ix = 2;
    }
    else if (sys==SYS_CMP) {
        if (freq==FREQ1_CMP)        ix = 0;
        else if (freq==FREQ3_CMP)   ix = 1;
        else if (freq==FREQL1)      ix = 2;
        else if (freq==FREQL5)      ix = 3;
        else if (freq==FREQ2_CMP)   ix = 4;
    }
    else if (sys==SYS_GLO) {
        if (freq==FREQ1_GLO)        ix = 0;
        else if (freq==FREQ2_GLO)   ix = 1;
    }
    return ix;
}
/* satellite antenna correction from IF combination to single frequency -----
* compute satellite antenna phase center offset in ecef
* args   : gtime_t time       I   time (gpst)
*          double *rs         I   satellite position and velocity (ecef)
*                                 {x,y,z,vx,vy,vz} (m|m/s)
*          int    sat         I   satellite number
*          int    freq        I   carrier frequency
*          nav_t  *nav        I   navigation data
*          double *dant_com   O   corrected satellite antenna phase center (ecef)
*                                 {x,y,z} (m) (apc->com)
*          double *dant_apc   O   corrected satellite antenna phase center (ecef)
*                                 {x,y,z} (m) (com->apc)
* return : none
* notes  : iono-free LC frequencies defined as follows:
*            GPS/QZSS : L1-L2   -> CoM -> APC
*            GLONASS  : G1-G2   -> CoM -> APC
*            Galileo  : E1-E5b  -> CoM -> APC
*            BDS      : B3I     -> CoM -> APC
*-----------------------------------------------------------------------------*/
static int corr_satant(gtime_t time, const double *rs, int sat, const nav_t *nav,
                        double obs_freq, double *dant)
{
    /* Note,
   The MADOCA-PPP correction is set as the following signal combination in APC,
   so if the user uses a different signal combination, it is necessary to correct the PCO.
   GPS(L1-L2), GLO(G1-G2), GAL(E1-E5a), QZS(L1-L5)
    */
    /* transfer from IF apc to CoM, then to single frequency apc */
    const pcv_t *p=&nav->pcvs[sat-1];
    double ex[3],ey[3],ez[3],es[3],r[3],rsun[3],gmst,erpv[5]={0},freq[2];
    double C1,C2,dant1,dant2,dant_com[3]={0},dant_apc[3]={0};
    int i,sys,ix,stat=0;

    dant_com[0]=dant_com[1]=dant_com[2]=0.0;
    dant_apc[0]=dant_apc[1]=dant_apc[2]=0.0;
    dant[0]=dant[1]=dant[2]=0.0;

    /* sun position in ecef */
    sunmoonpos(gpst2utc(time),erpv,rsun,NULL,&gmst);

    /* unit vectors of satellite fixed coordinates */
    for (i=0;i<3;i++) r[i]=-rs[i];
    if (!normv3(r,ez)) return stat;
    for (i=0;i<3;i++) r[i]=rsun[i]-rs[i];
    if (!normv3(r,es)) return stat;
    cross3(ez,es,r);
    if (!normv3(r,ey)) return stat;
    cross3(ey,ez,ex);

    /* iono-free LC coefficients */
    sys=satsys(sat,NULL);
    if (sys==SYS_GPS) { /* L1-L2 */
        freq[0]=FREQL1;
        freq[1]=FREQL2;
    }
    else if (sys==SYS_QZS) { /* L1-L5 */
        freq[0]=FREQL1;
        freq[1]=FREQL5;
    }
    else if (sys==SYS_GLO) { /* G1-G2 */
        freq[0]=sat2freq(sat,CODE_L1C,nav);
        freq[1]=sat2freq(sat,CODE_L2C,nav);
    }
    else if (sys==SYS_GAL) { /* E1-E5b */
        freq[0]=FREQL1;
        freq[1]=FREQE5b;
    }
    else if (sys==SYS_CMP) { /* Should be B1I-B3I */
        freq[0]=FREQ1_CMP;
        freq[1]=FREQ3_CMP;
        if (p->off[1][0]==0&&p->off[1][1]==0&&p->off[1][2]==0) return stat;
    }
    else return stat;
    ix = antix(obs_freq, sys);
    if (ix<0) return stat;

    C1= SQR(freq[0])/(SQR(freq[0])-SQR(freq[1]));
    C2=-SQR(freq[1])/(SQR(freq[0])-SQR(freq[1]));
    if (sys!=SYS_CMP) {
        if (p->off[0][0]==0.0&&p->off[0][1]==0.0&&p->off[0][2]==0.0) return stat;
        if (p->off[1][0]==0.0&&p->off[1][1]==0.0&&p->off[1][2]==0.0) return stat;
        for (i=0;i<3;i++) {
            /* iono-free LC */
            dant1=p->off[0][0]*ex[i]+p->off[0][1]*ey[i]+p->off[0][2]*ez[i];
            dant2=p->off[1][0]*ex[i]+p->off[1][1]*ey[i]+p->off[1][2]*ez[i];
            dant_com[i]=C1*dant1+C2*dant2; /* CoM */
        }
    }
    else {
        for (i=0;i<3;i++) {
            /* B3I */
            dant2=p->off[1][0]*ex[i]+p->off[1][1]*ey[i]+p->off[1][2]*ez[i];
            dant_com[i]=dant2;/* CoM */
        }
    }
    /* From CoM to APC */
    if (p->off[ix][0]==0&&p->off[ix][1]==0&&p->off[ix][2]==0) return stat;
    for (i=0;i<3;i++) {
        dant2=p->off[ix][0]*ex[i]+p->off[ix][1]*ey[i]+p->off[ix][2]*ez[i];
        dant_apc[i]=dant2;/* APC */
    }
    for (i=0;i<3;i++) dant[i]=dant_apc[i]-dant_com[i];
    stat = 1;
    return stat;
}
static void satantoff_ppp(gtime_t time, const double *rs, int sat, const nav_t *nav,
                          double obs_freq, double *dant, int frq)
{
    /* TODO: Need to change index */
    const pcv_t *pcv=&nav->pcvs[sat-1];
    double ex[3],ey[3],ez[3],es[3],r[3],rsun[3],gmst,erpv[5]={0},freq[2];
    double C1,C2,dant1,dant2;
    int i,sys,ix;

    trace(4,"satantoff_ppp: time=%s sat=%2d\n",time_str(time,3),sat);

    dant[0]=dant[1]=dant[2]=0.0;

    /* sun position in ecef */
    sunmoonpos(gpst2utc(time),erpv,rsun,NULL,&gmst);

    /* unit vectors of satellite fixed coordinates */
    for (i=0;i<3;i++) r[i]=-rs[i];
    if (!normv3(r,ez)) return;
    for (i=0;i<3;i++) r[i]=rsun[i]-rs[i];
    if (!normv3(r,es)) return;
    cross3(ez,es,r);
    if (!normv3(r,ey)) return;
    cross3(ey,ez,ex);

    /* iono-free LC coefficients */
    sys=satsys(sat,NULL);
    if (sys==SYS_GPS||sys==SYS_QZS) { /* L1-L2 */
        freq[0]=FREQL1;
        freq[1]=FREQL2;
    }
    else if (sys==SYS_GLO) { /* G1-G2 */
        freq[0]=sat2freq(sat,CODE_L1C,nav);
        freq[1]=sat2freq(sat,CODE_L2C,nav);
    }
    else if (sys==SYS_GAL) { /* E1-E5b */
        freq[0]=FREQL1;
        freq[1]=FREQE5b;
    }
    else if (sys==SYS_CMP) { /* B1I-B2I */
        freq[0]=FREQ1_CMP;
        freq[1]=FREQ2_CMP;
    }
    else if (sys==SYS_IRN) { /* B1I-B2I */
        freq[0]=FREQL5;
        freq[1]=FREQs;
    }
    else return;
    ix = antix(obs_freq, sys);
    // ix=freq_idx2ant_idx(sys,frq);
    if (ix<0) return;

    for (i=0;i<3;i++) {
        dant2=pcv->off[ix][0]*ex[i]+pcv->off[ix][1]*ey[i]+pcv->off[ix][2]*ez[i];
        dant[i]=dant2;/* APC */
    }
}
/* window fixed phase testing ------------------------------------------------*/
static int amb_test(rtk_t *rtk)
{
    const prcopt_t *opt=&rtk->opt;
    int i,f,na=rtk->win_n,stat=1,dof=0;
    double resc=0.0;

    if (!opt->arwinfix) return 0;

    if (na>=opt->arwinfix) {
        for (i=0;i<opt->arwinfix-1;i++) {
            rtk->win_resc[i]=rtk->win_resc[i+1];
            rtk->win_nfix[i]=rtk->win_nfix[i+1];
        }
        na=opt->arwinfix-1;
        rtk->win_resc[na]=0.0;
        rtk->win_nfix[na]=0;
    }

    /* window residual assignment */
    for (i=0;i<MAXSAT;i++) {
        for (f=0;f<opt->nf&&f<NFREQ;f++) {
            if (!rtk->ssat[i].fix[f]) continue;
            rtk->win_resc[na]+=rtk->ssat[i].resc[f][1];
            rtk->win_nfix[na]++;
        }
    }

    /* sum window carrier phase residual */
    for (i=0;i<na+1;i++) {
        resc += rtk->win_resc[i];
        dof  += rtk->win_nfix[i];
    }

    if (dof > 200) {
        printf("Hello World!\n");
    }

    /* hypothesis testing */
    if (dof && resc > chisqr[dof-1]) {
        stat = 0;
        rtk->win_n=0; /* reset window */
        for (i=0;i<opt->arwinfix;i++) {
            rtk->win_resc[i]=0.0;
            rtk->win_nfix[i]=0;
        }
        trace(3, "amb_test: window fixed phase test failed: resc=%.3f dof=%d\n",resc, dof);
    }
    else {
        rtk->win_n++;
    }

    return stat;
}
/* phase and code residuals --------------------------------------------------*/
static int ppp_res(int post, const obsd_t *obs, int n, const double *rs,
                   const double *dts, const double *var_rs, const int *svh,
                   const double *dr, int *exc, const nav_t *nav,
                   const double *x, rtk_t *rtk, double *v, double *H, double *R,
                   double *azel, const double *rpos, int *vflg)
{
    prcopt_t *opt=&rtk->opt;
    double y,r,r_,cdtr,bias,C=0.0,rr[3],pos[3],e[3],dtdx[3],L[NFREQ],P[NFREQ],Lc,Pc;
    double var[MAXOBS*2*NFREQ],dtrp=0.0,dion=0.0,vart=0.0,vari=0.0,ifb,freq,rel_s=0.0;
    double dantr[NFREQPCV]={0},dants[NFREQPCV]={0},uddp[3],udda[3],uddl[3];
    double ve[MAXOBS*2*NFREQ]={0},vmax=0;
    double dts_,*rs_,*Rcorr; /* calibrate antenna com to apc */
    char str[32],satstr[6];
    int ne=0,obsi[MAXOBS*2*NFREQ]={0},frqi[MAXOBS*2*NFREQ],maxobs,maxfrq,rej;
    int i,j,k,sat,sys,nv=0,nc=0,nx,stat=1,frq,code,zf=0;

    nx=rtk->nx;

    time2str(obs[0].time,str,2);
    rs_ = mat(6,n);
    if (opt->sateph==EPHOPT_PRECCOM) {
        for (i=0;i<n;i++) {
            for (j=0;j<6;j++) rs_[j+i*6]=rs[j+i*6];
        }
    }

    /* initialize residual vectors */
    if (!post) {
        for (i=0;i<MAXSAT;i++) {
            for (j=0;j<opt->nf&&j<NFREQ;j++) {
                rtk->ssat[i].factp[j] = rtk->ssat[i].factp[j] =
                rtk->ssat[i].p_std[j] = rtk->ssat[i].c_std[j] = 0.0;
                for (k=0;k<NRES;k++) {
                    rtk->ssat[i].resc[j][k] = rtk->ssat[i].resp[j][k] =
                    rtk->ssat[i].resd[j][k] = rtk->ssat[i].rest[j][k] = 0.0;
                }
            }
        }
    }
    for (i=0;i<MAXSAT;i++) for (j=0;j<opt->nf&&j<NFREQ;j++) rtk->ssat[i].vsat[j]=0;

    for (i=0;i<3;i++) rr[i]=opt->mode==PMODE_PPP_FIXED?opt->ru[i]:(x[i]+dr[i]);
    for (i=0;i<4;i++) rtk->nb[i]=0;

    ecef2pos(rr,pos);
    for (i=0;i<n&&i<MAXOBS;i++) {
        sat=obs[i].sat;
        satno2id(sat,satstr);

        if ((r=geodist(rs+i*6,rr,e))<=0.0||
            satazel(pos,e,azel+i*2)<opt->elmin||opt->mode==PMODE_PPP_FIXED?0:(obs[i].D[0]==0.0)) {
            exc[i]=1;
            continue;
        }
        if (!(sys=satsys(sat,NULL))||!rtk->ssat[sat-1].vs||
            satexclude(sat,var_rs[i],svh[i],opt)||exc[i]) {
            exc[i]=1;
            continue;
        }
        /* tropospheric and ionospheric model */
        if (!model_trop(obs[i].time,pos,azel+i*2,opt,x,dtdx,nav,&dtrp,&vart)||
            !model_iono(obs[i].time,pos,azel+i*2,opt,sat,x,nav,&dion,&vari)) {
            continue;
        }
        /* satellite and receiver antenna model */
        if (opt->posopt[0]) satantpcv(rs+i*6,rr,nav->pcvs+sat-1,dants);
        antmodel(opt->pcvr,opt->antdel[0],azel+i*2,opt->posopt[1],dantr);

        /* phase windup model */
        if (!model_phw(rtk->sol.time,sat,nav->pcvs[sat-1].type,
                       opt->posopt[2]?2:0,rs+i*6,rr,&rtk->ssat[sat-1].phw)) {
            continue;
        }
        /* corrected phase and code measurements */
        corr_meas(obs+i,nav,azel+i*2,&rtk->opt,dantr,dants,
                  rtk->ssat[sat-1].phw,L,P,&Lc,&Pc);

        /* Shapiro correction */
        rel_s = shapiro(rs+i*6,rr);

        /* stack phase and code residuals {L1,P1,L2,P2,...} */
        for (j=0;j<2*NF(opt);j++) {
            ifb=bias=0.0;
            code=j%2; /* 0=phase, 1=code */
            frq=j/2;

            if ((post||rtk->wsse_flg)&&opt->fdeopt>=FDEOPT_CODE_NIS&&!rtk->ssat[sat-1].fsat[frq]) continue;

            if (opt->ionoopt==IONOOPT_IFLC) {
                if ((y=code==0?Lc:Pc)==0.0) continue;
            }
            else {
                /* Both L and P should be available */
                if ((y=code==0?L[frq]:P[frq])==0.0) continue;

                if ((freq=sat2freq(sat,obs[i].code[frq],nav))==0.0) continue;
                C=SQR(FREQL1/freq)*(code==0?-1.0:1.0);

                double dant=0,dant_apc[3]={0};
                if (opt->sateph==EPHOPT_PRECCOM) {
                    satantoff_ppp(obs[i].time,rs_+i*6,sat,nav,freq,dant_apc,frq);
                    for (k=0;k<3;k++) rs_[k+i*6]+=dant_apc[k];
                    r_ = geodist(rs_+i*6,rr,e);
//                    if (frq==2&&obs[i].code[0]!=CODE_NONE&&obs[i].code[1]!=CODE_NONE) {
//                        dts_ = corr_clk(obs+i, nav, &dts[i*2], &rtk->opt, obs[i].code[0], obs[i].code[1]);
//                    }
                }
                else if (opt->sateph==EPHOPT_SSRAPC||opt->sateph==EPHOPT_SSRCOM){
                    /* satellite apc correction */
                    if (code!=2&&corr_satant(obs[0].time,rs+i*6,sat,nav,freq,dant_apc)) {
                        dant = dot(dant_apc,e,3);
                        y -= dant;
                    }
                }
            }

            if (H) {
                for (k=0;k<nx;k++) H[k+nx*nv]=k<3?-e[k]:0.0; /* Position */
            }

            /* receiver clock */
            switch (satsys_bd2(sat,NULL)) {
                case SYS_GLO: k=1; break;
                case SYS_GAL: k=2; break;
                case SYS_CMP: k=3; break; /* BDS-3 */
                case SYS_IRN: k=4; break;
                case SYS_QZS: k=5; break;
                case SYS_BD2: k=6; break; /* BDS-2 */
                default:      k=0; break;
            }
            /* xiRc(insopt)+0: GPS receiver clock
             * xiRc(insopt)+1: GLO receiver clock
             * xiRc(insopt)+2: GAL receiver clock
             * xiRc(insopt)+3: BDS receiver clock
             * xiRc(insopt)+4: IRN receiver clock
             * */
            cdtr=x[IC(k,opt)];

            if (H) {
                H[(IC(k,opt)+nx*nv)]=1.0;
            }

            if (frq==2&&code==1) { /* 3rd-frequency-receiver-bias */
                ifb=x[I3(k,opt)];
                // ifb_std=SQRT(cov[I3(k,opt)+I3(k,opt)*nx]);
                if (H) {
                    H[(I3(k,opt)+nx*nv)]=1.0;
                }
            }
            if (frq==3&&code==1) { /* 4th-frequency-receiver-bias */
                ifb=x[I3(k,opt)];
                // ifb_std=SQRT(cov[I4(k,opt)+I4(k,opt)*nx]);
                if (H) {
                    H[(I3(k,opt)+nx*nv)]=1.0;
                }
            }
            if (opt->tropopt==TROPOPT_EST||opt->tropopt==TROPOPT_ESTG) {
                for (k=0;k<(opt->tropopt>=TROPOPT_ESTG?3:1);k++) {
                    if (H) {
                        H[(IT(opt)+k+nx*nv)]=dtdx[k];
                    }
                }
            }
            if (opt->ionoopt==IONOOPT_EST||opt->ionoopt==IONOOPT_EST_ADPT) {
                int ii=II(sat,opt);
                if (rtk->x[ii]==0.0) continue;
                /* The vertical iono delay is estimated, but the residual is
                 * in the direction of the slant, so apply the slat factor
                 * mapping function. */
//                H[II(sat,opt)+nx*nv]=C*ionmapf(pos,azel+i*2);
                if (H) {
                    H[ii+nx*nv]=C;
                }
            }
            // if (frq==2&&code==1) { /* L5-receiver-dcb */
            //     dcb+=(tc?rtk->ins.x[xiDl(insopt)]:rtk->x[ID(opt)]);
            //     if (H) {
            //         H[(tc?xiDl(insopt):ID(opt))+nx*nv]=1.0;
            //     }
            // }
            if (code==0) {
                /* Need to check ib */
                int ib=IB(sat,frq,opt);
                if ((bias=x[ib])==0.0) continue;
                if (opt->ambopt==AMBOPT_CYC) {
                    /* phase bias (cycle) */
                    bias=0.0;
                    for (k=0;k<frq+1;k++) {
                        if (H) {
                            H[ib+nx*nv]=CLIGHT/freq; /* lambda */
                        }
                        bias+=x[ib]; /* cycle */
                    }
                    bias*=CLIGHT/freq; /* meter=cycle*lam */
                }
                else {
                    if (H) {
                        H[ib+nx*nv]=1.0;
                    }
                }
            }
            /* residual */
            double res;
            if (opt->sateph==EPHOPT_PRECCOM) {
                /* Estimation parameter: receiver clk, iono, trop, amb */
                res = y-(r_+cdtr-CLIGHT*(dts[i*2])+dtrp+C*dion+bias+ifb-rel_s);
            }
            else {
                res = y-(r+cdtr-CLIGHT*dts[i*2]+dtrp+C*dion+bias+ifb-rel_s);
            }
            if (v) v[nv]=res;

            if (code==0) rtk->ssat[sat-1].resc[frq][post?1:0]=res;          /* carrier phase */
            else if (code==1) rtk->ssat[sat-1].resp[frq][post?1:0]=res;     /* pseudorange */

            /* variance */
            var[nv]=varerr(sat,sys,azel[1+i*2],
                           SNR_UNIT*rtk->ssat[sat-1].snr_rover[frq],
                           j,opt,obs+i);
            var[nv] +=vart+SQR(C)*vari+var_rs[i];
            if (sys==SYS_GLO&&code==1) var[nv]+=VAR_GLO_IFB;

            /* calculate normalized residual for window ambiguity test */
            if (post==POST_FIX) {
                rtk->ssat[sat-1].resc[frq][1]=res*res/var[nv]; /* normalized post-fit residual squared */
            }

            // trace(3,"%s sat=%2d %s%d res=%9.4f sig=%9.4f el=%4.1f\n",str,sat,
            //       code?"P":"L",frq+1,res,sqrt(var[nv]),azel[1+i*2]*R2D);
            trace(3,"ppp_res: post=%d %s %s sat=%3d %s%s res=%9.4f sig=%9.4f el=%4.1f cdtr=%7.4f "
                             "C=%7.4f dion=%7.4f dtrp=%7.4f bias=%9.4f ifb=%9.4f fix=%d\n",
                post,str,satstr,sat,j%2?"C":"L",code2obs(obs[i].code[j/2]),v[nv],sqrt(var[nv]),azel[1+i*2]*R2D,
                cdtr,C,dion,dtrp,bias,ifb,rtk->ssat[sat-1].fix[j/2]);
            /* reject satellite by pre-fit residuals */
            if (!post&&opt->maxinno[code]>0.0&&fabs(res)>opt->maxinno[code]) {
                trace(2,"outlier (%d) rejected %s sat=%2d %s%d res=%9.4f el=%4.1f\n",
                      post,str,sat,code?"P":"L",frq+1,res,azel[1+i*2]*R2D);
                exc[i]=1; rtk->ssat[sat-1].rejc[frq]++;
                continue;
            }
            /* record large post-fit residuals */
            if (post&&fabs(res)>sqrt(var[nv])*THRES_REJECT) {
                obsi[ne]=i; frqi[ne]=j; ve[ne]=res; ne++;
            }
            if (code==0) {
                rtk->ssat[sat-1].vsat[frq]=1;
                rtk->ssat[sat-1].fsat[frq]=1;
            }

            if (!post) {
                Gobs[sat - 1] = 1;
                Gamb[sat - 1][frq] = 1;
            }
            vflg[nv] = (sat<<8)|(code<<4)|frq;
            rtk->nb[code]++;
            nv++;
        }
    }
    /* reject satellite with large and max post-fit residual */
    if (post&&ne>0) {
        vmax=ve[0]; maxobs=obsi[0]; maxfrq=frqi[0]; rej=0;
        for (j=1;j<ne;j++) {
            if (fabs(vmax)>=fabs(ve[j])) continue;
            vmax=ve[j]; maxobs=obsi[j]; maxfrq=frqi[j]; rej=j;
        }
        sat=obs[maxobs].sat;
        trace(2,"outlier (%d) rejected %s sat=%2d %s%d res=%9.4f el=%4.1f\n",
              post,str,sat,maxfrq%2?"P":"L",maxfrq/2+1,vmax,azel[1+maxobs*2]*R2D);
        exc[maxobs]=1; rtk->ssat[sat-1].rejc[maxfrq%2]++; stat=0;
        ve[rej]=0;
    }

    /* constraint to Doppler velocity */
    if (opt->doppler_vel) {
        nv+=const_vel(post,obs,n,exc,nav,x,rs,dts,rr,azel,rtk,
                      v?(v+nv):NULL,H?(H+nv*nx):NULL,var+nv,vflg+nv,vflg,nv);
    }

    /* fault detection and adjust measurement covariance */
    if (nv&&(opt->fdeopt!=FDEOPT_NONE||opt->akfopt!=AKFOPT_NONE)) {
        fde_meas(post,rtk,v,H,x,rtk->P,var,nx,nv,vflg);
    }

    /* constraint to local correction */
    if (!post && opt->ionocorr && nv) {
        Rcorr=mat(nv,nv);
        nc=const_corr(obs,n,exc,nav,x,pos,azel,rtk,v+nv,H+nv*nx,var+nv,vflg+nv,Rcorr,vflg,nv);
    }
    /* constraint to MADOCA correction */
    else if(!post && opt->ionomdc && nv) {
        nv+=const_iono_corr(rtk,obs,nav,n,azel,exc,rr,x,v+nv,H+nv*nx,var+nv,vflg);
    }

    if (R && opt->ionocorr) {
        for (i=0;i<nv+nc;i++) for (j=0;j<nv+nc;j++) {
            R[i+j*(nv+nc)]=i==j?var[i]:0.0;
        }
    }

    /* Single difference measurement covariance */
    if (nc && R && opt->ionocorr) {
        for (i=nv;i<nv+nc;i++) for (j=nv;j<nv+nc;j++) {
            R[i+j*(nv+nc)] = Rcorr[(i-nv)+(j-nv)*nc];
        }
        free(Rcorr);
    }
    free(rs_);
    return post?stat:(nv+nc);
}
/* initialize previous observations ------------------------------------------*/
extern void initpreobs()
{
    trace(3,"initpreobs:\n");

    pre_obs = (obsd_t *)malloc(sizeof(obsd_t)*MAXOBS*2); /* for rover and base */
}
/* free previous observations ------------------------------------------------*/
extern void freepreobs()
{
    trace(3,"freepreobs:\n");

    free(pre_obs);
}
/* number of estimated states ------------------------------------------------*/
extern int pppnx(const prcopt_t *opt)
{
    return NX(opt);
}
/* update solution status ----------------------------------------------------*/
static void update_stat(rtk_t *rtk, const obsd_t *obs, int n, int stat)
{
    const prcopt_t *opt=&rtk->opt;
    int i,j;
    int ip,na,nx,ivx,ivy,ivz;
    double *xa,*Pa,*x,*P,rr[(opt)->dynamics?6:3],vr[3]; /* if dynamic, record position and velocity */
    /* tc=0: common rtk mode
     * tc=1: tightly coupled mode
     * */
    xa=rtk->xa;
    Pa=rtk->Pa;
    na=rtk->na;
    nx=rtk->nx;

    x=rtk->x;
    P=rtk->P;

    ip=0;
    /* index of rover station velocity states */
    ivx=3;
    ivy=4;
    ivz=5;

    /* test # of valid satellites */
    rtk->sol.ns=0;
    for (i=0;i<n&&i<MAXOBS;i++) {
        for (j=0;j<opt->nf&&j<NFREQ;j++) {
            if (!rtk->ssat[obs[i].sat-1].vsat[j]) continue;
            rtk->ssat[obs[i].sat-1].lock[j]++;
            rtk->ssat[obs[i].sat-1].outc[j]=0;
            if (j==0) rtk->sol.ns++;
        }
    }
    rtk->sol.stat=rtk->sol.ns<MIN_NSAT_SOL?SOLQ_NONE:stat;

    if (rtk->sol.stat==SOLQ_FIX||stat==SOLQ_FIX_WL) {
        matcpy(rr,rtk->xa,1,3);
        for (i=0;i<3;i++) {
            rtk->sol.rr[i]=rr[i];
            rtk->sol.qr[i]=(float)Pa[(i+ip)+(i+ip)*na];
        }
        rtk->sol.qr[3]=(float)Pa[1+ip];
        rtk->sol.qr[4]=(float)Pa[2+ip+na];
        rtk->sol.qr[5]=(float)Pa[2+ip];
    }
    else {
        matcpy(rr,rtk->x,1,3);
        for (i=0;i<3;i++) {
            rtk->sol.rr[i]=rr[i];
            rtk->sol.qr[i]=(float)P[(i+ip)+(i+ip)*nx];
        }
        rtk->sol.qr[3]=(float)P[1+ip];
        rtk->sol.qr[4]=(float)P[2+ip+nx];
        rtk->sol.qr[5]=(float)P[2+ip];

        if (rtk->opt.dynamics) { /* velocity and covariance */
            for (i=3;i<6;i++) {
                rtk->sol.rr[i]=rtk->x[i];
                rtk->sol.qv[i-3]=(float)rtk->P[i+i*rtk->nx];
            }
            rtk->sol.qv[3]=(float)rtk->P[4+3*rtk->nx];
            rtk->sol.qv[4]=(float)rtk->P[5+4*rtk->nx];
            rtk->sol.qv[5]=(float)rtk->P[5+3*rtk->nx];
        }
    }
    /* Doppler aiding */
    if (rtk->opt.doppler_vel) {
        for (i=3;i<6;i++) {
            rtk->sol.rr[i]=rtk->x[i];
            rtk->sol.qv[i-3]=(float)P[(ivx+i)+(ivx+i)*nx];
        }
        rtk->sol.qv[3]=(float)P[ivy+ivx*nx];
        rtk->sol.qv[4]=(float)P[ivz+ivy*nx];
        rtk->sol.qv[5]=(float)P[ivz+ivx*nx];
    }
    int idt=IC(0,opt);

    if (stat==SOLQ_FIX_WL) stat=SOLQ_PPP;
    rtk->sol.stat=rtk->sol.ns<MIN_NSAT_SOL?SOLQ_NONE:stat;

    rtk->sol.dtr[0]=x[IC(0,opt)]/CLIGHT;  /* [s] */
    for (i=1;i<7;i++) {
        rtk->sol.dtr[i]=(x[IC(i,opt)]-x[IC(0,opt)])/CLIGHT;
    }
    if (rtk->opt.doppler_vel) {
        rtk->sol.dtrr = x[ICd(opt)];
    }

    for (i=0;i<n&&i<MAXOBS;i++) for (j=0;j<opt->nf&&j<NFREQ;j++) {
        rtk->ssat[obs[i].sat-1].snr_rover[j]=obs[i].SNR[j];
        rtk->ssat[obs[i].sat-1].snr_base[j] =0;
    }
    for (i=0;i<MAXSAT;i++) for (j=0;j<opt->nf&&j<NFREQ;j++) {
        if (rtk->ssat[i].slip[j]&3) rtk->ssat[i].slipc[j]++;
        if (rtk->ssat[i].fix[j]==2&&stat!=SOLQ_FIX) rtk->ssat[i].fix[j]=1;
    }
}
/* test hold ambiguity -------------------------------------------------------*/
static int test_hold_amb(rtk_t *rtk)
{
    int i,j,stat=0;

    /* no fix-and-hold mode */
    if (rtk->opt.modear!=ARMODE_FIXHOLD) return 0;

    /* reset # of continuous fixed if new ambiguity introduced */
    for (i=0;i<MAXSAT;i++) {
        if (rtk->ssat[i].fix[0]!=2/*&&rtk->ssat[i].fix[1]!=2*/) continue;
        for (j=0;j<MAXSAT;j++) {
            if (rtk->ssat[j].fix[0]!=2&&rtk->ssat[j].fix[1]!=2) continue;
            if (!rtk->ambc[j].flags[i]||!rtk->ambc[i].flags[j]) stat=1;
            rtk->ambc[j].flags[i]=rtk->ambc[i].flags[j]=1;
        }
    }
    if (stat) {
        rtk->nfix=0;
        return 0;
    }
    /* test # of continuous fixed */
    return ++rtk->nfix>=rtk->opt.minfix;
}

/* range rate residuals ------------------------------------------------------*/
static int restdcp(rtk_t *rtk, const obsd_t *obs, int n, const double *rs, const double *dts,
                   const double *pre_rs, const double *pre_dts, const nav_t *nav,
                   const double *rr, const double *x, double *azel, double *v, double *H)
{
    double r,pre_r,resL,preL,cur_rr[3]={0.0};
    double freq,rate,pos[3],e[3],pre_e[3],vs[3],cosel,sig;
    int i,j,k,sat,sys,nv=0;

    trace(3,"restdcp  : n=%d\n",n);

    for (i=0;i<3;i++) {
        cur_rr[i]=nav->ini_pos[i]+x[i];
    }
    ecef2pos(rr,pos);

    for (i=0;i<n;i++) {
        sat = obs[i].sat;
        for (j=0;j<pre_obsn;j++) {
            if (sat!=pre_obs[j].sat) continue;
            if ((r=geodist(rs+i*6,cur_rr,e))<=0.0||satazel(pos,e,azel+i*2)<rtk->opt.elmin) break;  /* rr: LS solution */
            if ((pre_r=geodist(pre_rs+j*6,nav->ini_pos,pre_e))<=0.0) break;  /* pre_rr: previous LS solution */
            if (obs[i].L[0]==0.0||pre_obs[j].L[0]==0.0) break;
            if ((freq=sat2freq(sat,obs[i].code[0],nav))==0.0) break;
            if (!(sys=satsys(sat,NULL))) break;
            if (rtk->ssat[sat].slip[0]) break;

            resL = obs[i].L[0]*CLIGHT/freq-(r-CLIGHT*dts[i*2]);
            preL = pre_obs[j].L[0]*CLIGHT/freq-(pre_r-CLIGHT*pre_dts[j*2]);

            sig = sin(azel[1+i*2])/0.02;

            v[nv] = resL - preL - x[3];
            v[nv]/=sig;

            /* design matrix */
            for (k=0;k<4;k++) {
                H[k+nv*4]=((k<3)?-e[k]:1.0)/sig;
            }
            nv++;
            break;
        }
    }
    return nv;
}
static void est_tdcp_vel(rtk_t *rtk, const obsd_t *obs, int n, const double *rs, const double *dts,
                         const nav_t *nav, const prcopt_t *opt, sol_t *sol, double *azel)
{
    if (pre_obsn==0) return;

    double x[4]={0.0},dx[4],Q[16],*v,*H;
    double *pre_rs,*pre_dts,*pre_var;
    int pre_svh[MAXOBS];

    /* previous satellite positions and clocks */
    pre_rs=mat(6,pre_obsn); pre_dts=mat(2,pre_obsn); pre_var=mat(1,pre_obsn);
    satposs(pre_obs[0].time,pre_obs,pre_obsn,nav,opt->sateph,pre_rs,pre_dts,pre_var,pre_svh);
    int i,j,nv;

    v=mat(n,1); H=mat(4,n);

    for (i=0;i<MAX_ITER;i++) {

        if ((nv=restdcp(rtk,obs,n,rs,dts,pre_rs,pre_dts,nav,sol->rr,x,azel,v,H))<4) {
            break;
        }
        /* least square estimation */
        if (lsq(H,v,4,nv,dx,Q)) break;

        for (j=0;j<4;j++) x[j]+=dx[j];

        if (norm(dx,4)<1E-6) {
            trace(3,"est_tdcp_vel : vx=%.3f vy=%.3f vz=%.3f, n=%d\n",x[0],x[1],x[2],n);
            break;
        }
    }
    free(v); free(H); free(pre_rs); free(pre_dts); free(pre_var);
}
/* precise point positioning -------------------------------------------------*/
extern void pppos(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav)
{
    const prcopt_t *opt=&rtk->opt;
    double *rs,*dts,*var,*v,*H,*R,*azel,*xp,*Pp,*Qp,dr[3]={0},std[3];
    char str[32];
    int i,j,nv,info,svh[MAXOBS],exc[MAXOBS]={0},vflg[MAXOBS*NFREQ*4+1],stat=SOLQ_SINGLE,ret;
    /* add ins part */
    int nx,k;
    double rr[3];
    /* tc=0: common rtk mode
     * tc=1: tightly coupled mode
     * */

    double tow = time2gpst(obs[0].time, NULL);
    time2str(obs[0].time,str,2);
    trace(3,"pppos   : time=%s tow=%.3f nx=%d n=%d\n",str,tow,rtk->nx,n);

    rs=mat(6,n); dts=mat(2,n); var=mat(1,n); azel=zeros(2,n);

    for (i=0;i<MAXSAT;i++) for (j=0;j<opt->nf&&j<NFREQ;j++) {
        rtk->ssat[i].fix[j]=0;
        rtk->ssat[i].vsat[j]=0;
        rtk->ssat[i].fsat[j]=0;
    }
    for (i=0;i<n&&i<MAXOBS;i++) for (j=0;j<opt->nf;j++) {
            rtk->ssat[obs[i].sat-1].snr_rover[j]=obs[i].SNR[j];
            rtk->ssat[obs[i].sat-1].snr_base[j] =0;
    }



    /* satellite positions and clocks */
    satposs(obs[0].time,obs,n,nav,rtk->opt.sateph,rs,dts,var,svh);

    /* temporal update of ekf states */
    udstate_ppp(rtk,obs,n,nav);

    /* exclude measurements of eclipsing satellite (block IIA) */
    if (rtk->opt.posopt[3]) {
        testeclipse(obs,n,nav,rs);
    }
    /* earth tides correction */
    if (opt->tidecorr) {
        tidedisp(gpst2utc(obs[0].time),rtk->x,opt->tidecorr==1?1:7,&nav->erp,
                 opt->odisp[0],dr);
    }
    nv=n*rtk->opt.nf*2+MAXSAT+3;
    nx=rtk->nx;

    xp=mat(nx,1); Pp=zeros(nx,nx); Qp=zeros(nx,nx);
    v=mat(nv,1); H=mat(nx,nv); R=mat(nv,nv);

    /* backup ins states */

    for (i=0;i<MAX_ITER;i++) {
        matcpy(rr,xp,1,3);
        matcpy(xp,rtk->x,rtk->nx,1);
        matcpy(Pp,rtk->P,rtk->nx,rtk->nx);

        /* prefit residuals */
        if (!(nv=ppp_res(0,obs,n,rs,dts,var,svh,dr,exc,nav,xp,rtk,v,H,R,azel,rr,vflg))) {
            trace(2,"%s ppp (%d) no valid obs data\n",str,i+1);
            break;
        }
        if ((info=filter2(rtk,xp,Pp,Qp,H,v,R,rtk->nx,nv,vflg,0))!=0) {
            trace(2,"%s ppp (%d) filter error info=%d\n",str,i+1,info);
            break;
        }
        /* postfit residuals */
        if (ppp_res(i+1,obs,n,rs,dts,var,svh,dr,exc,nav,xp,rtk,v,H,R,azel,rr,vflg)) {
            if (rtk->wsse_flg) continue;
            matcpy(rtk->x,xp,rtk->nx,1);
            matcpy(rtk->P,Pp,rtk->nx,rtk->nx);
            stat=SOLQ_PPP;
            break;
        }
    }
    if (i>=MAX_ITER) {
        trace(2,"%s ppp (%d) iteration overflows\n",str,i);
    }
    /* update process noise of ionosphere delay */
    if (rtk->opt.ionoopt==IONOOPT_EST_ADPT) {
        for (i=0;i<n;i++) {
            j=II(obs[i].sat,&rtk->opt);
            rtk->Q[j+j*rtk->nx]=rtk->opt.forgetion*rtk->Q[j+j*rtk->nx]+
                                (1.0-rtk->opt.forgetion)*SQR(rtk->opt.afgainion)*Qp[j+j*rtk->nx];
        }
    }
    /* update process noise of pos, vel, and acc */
    if (rtk->opt.prnadpt) {
        int np=NP(opt);
        for (i=0;i<np;i++) for (j=0;j<np;j++) {
            rtk->Q[i+j*rtk->nx]=rtk->opt.forgetpva*rtk->Q[i+j*rtk->nx]+
                    (1.0-rtk->opt.forgetpva)*SQR(rtk->opt.afgainpva)*Qp[i+j*rtk->nx];
        }
    }

    if (stat==SOLQ_PPP) {
        matcpy(rr,xp,1,3);

        if ((ret=ppp_ar_dev2(rtk,obs,n,exc,nav,azel,xp,Pp)) /*ppp_ar_dev(rtk,obs,n,exc,nav,azel,xp,Pp)*/
            &&ppp_res(POST_FIX,obs,n,rs,dts,var,svh,dr,exc,nav,xp,rtk,v,H,R,azel,rr,vflg))
        {
            matcpy(rtk->xa,xp,rtk->nx,1);
            matcpy(rtk->Pa,Pp,rtk->nx,rtk->nx);

            for (i=0;i<3;i++) std[i]=sqrt(Pp[(i)+(i)*rtk->nx]);
            // if (norm(std,3)<opt->thresar[1]) stat=SOLQ_FIX;
            if (ret>1) stat=SOLQ_FIX;    /* narrow-lane fixed */
            else       stat=SOLQ_FIX_WL; /* only wide-lane fixed */
        }
        else {
            rtk->nfix=0;
            for (i=0;i<opt->arwinfix;i++) {
                rtk->win_resc[i]=0.0;   /* reset fixed phase residuals */
                rtk->win_nfix[i]=0;     /* reset fixed phase count */
            }
        }

        if (opt->tdcp_vel) {
            for (i=0;i<3;i++) pre_rr_[i]=rtk->sol.rr[i]; /* previous LS solution */
        }
        /* update solution status */
        update_stat(rtk,obs,n,stat);

        /* update previous observations */
        update_obs(rtk,obs,nav,n);

        if (opt->tdcp_vel) {
            // est_tdcp_vel(rtk,obs,n,rs,dts,nav,opt,&rtk->sol,azel);
            if (rtk->sol.stat==SOLQ_NONE||rtk->sol.stat==SOLQ_SINGLE) {
                pre_obsn=0;
                for (i=0;i<3;i++) pre_rr[i]=0.0; /* previous precise solution */
            }
        }

        if (stat==SOLQ_FIX && amb_test(rtk) && test_hold_amb(rtk)) {
            matcpy(rtk->x,xp,rtk->nx,1);
            matcpy(rtk->P,Pp,rtk->nx,rtk->nx);
            trace(3,"pppos(%4d): %s hold ambiguity nfix=%4d / %4d\n",__LINE__,str,rtk->nfix,rtk->opt.minfix);
            // rtk->nfix=0;
        }
    }

    free(rs); free(dts); free(var); free(azel);
    free(xp); free(Pp); free(v); free(H); free(R); free(Qp);
}