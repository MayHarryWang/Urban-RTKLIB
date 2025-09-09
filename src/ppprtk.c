//
// Created by User on 2024/12/1.
//
#include "../include/rtklib.h"

#define INTERPMODE 1
#define MAXREF 2                    /* max interation of searching reference sat */
#define MAX_ITER    8               /* max number of iterations */
#define MIN_NSAT_SOL 4              /* min satellite number for solution */

#define POSL1         1         /* L1 single freq positioning */
#define POSL1L2       2         /* L1+L2 dual freq positioning */
#define POSL1L5       3         /* L1+L5 dual freq positioning */
#define POSL1L2L5     4         /* L1+L2+L5 triple freq positioning */
#define POSL1L5_L2    5         /* L1+L5(or L2) dual freq positioning */

#define THRES_MW_JUMP 10.0
/* initial variances */
#define VAR_POS     SQR(30.0)       /* initial variance of receiver pos ((m)^2) */
#define VAR_VEL     SQR(1.0)        /* initial variance of receiver acc ((m/s)^2) */
#define VAR_ACC     SQR(1.0)        /* initial variance of receiver acc ((m/ss)^2) */
#define VAR_CLK     SQR(100.0)      /* receiver clock (m^2) */
#define VAR_ZTD     SQR(  0.3)      /*   ztd (m^2) */
#define VAR_GRA     SQR(0.001)      /*   gradient (m^2) */
#define VAR_DCB     SQR(30.0)       /* init variance dcb (m^2) */
#define VAR_BIAS    SQR(60.0)       /* init variance phase-bias (cycle^2) */
#define VAR_IONO    SQR(30.0)       /* init variance iono-delay */
#define INIT_ZWD    0.001           /* initial zwd (m) */
#define BASELEN  1000.0      /* baseline length(m):1km=>5mm,2km->10mm,10km->50mm */

#define ERR_SAAS    0.3             /* saastamoinen model error std (m) */
#define ERR_BRDCI   0.5             /* broadcast iono model error factor */
#define ERR_CBIAS   0.3             /* code bias error std (m) */
#define REL_HUMI    0.7             /* relative humidity for saastamoinen model */
#define GAP_RESION  120             /* default gap to reset ionos parameters (ep) */

#define EFACT_GPS_L5 5.0           /* error factor of GPS/QZS L5 */

#define SQR(x)      ((x)*(x))
#define SQRT(x)     ((x)<=0.0||(x)!=(x)?0.0:sqrt(x))
#define MAX(x,y)    ((x)>(y)?(x):(y))
#define MIN(x,y)    ((x)<(y)?(x):(y))
#define ROUND(x)    (int)floor((x)+0.5)

#define NP(opt)     ((opt)->dynamics==0?3:9) /* number of pos solution */
#define NF(opt)     ((opt)->nf)
#define NI(opt)     ((((opt)->ionoopt!=IONOOPT_EST)&&((opt)->ionoopt!=IONOOPT_EST_ADPT))?0:MAXSAT)
#define NT(opt)     ((opt)->tropopt<TROPOPT_EST?0:((opt)->tropopt<TROPOPT_ESTG?1:3))
#define NL(opt)     ((opt)->glomodear!=2?0:NFREQGLO)
#define NB(opt)     ((opt)->mode<=PMODE_DGPS?0:MAXSAT*NF(opt))
#define NR(opt)     (NP(opt)+NI(opt)+NT(opt)+NL(opt))
#define NX(opt)     (NR(opt)+NB(opt))  /* number of estimated states */
#define II(s,opt)   (NP(opt)+(s)-1)    /* ionos (s:satellite no) */
#define ITT(opt)    (NP(opt)+NI(opt))
#define IB(s,f,opt) (NR(opt)+MAXSAT*(f)+(s)-1)    /* state index of phase bias */

/* nominal yaw-angle ---------------------------------------------------------*/
static double yaw_nominal(double beta, double mu)
{
    if (fabs(beta)<1E-12&&fabs(mu)<1E-12) return PI;
    return atan2(-tan(beta),sin(mu))+PI;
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
    double sinel=sin(el),var;
    int frq,code;

    frq=f/2;code=f%2; /* 0=phase, 1=code, 2=Doppler */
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
    var=(a*a+b*b/sinel/sinel);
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
/* constraint to local correction --------------------------------------------*/
static int const_corr(const obsd_t *obs, int n, const int *exc,
                      const nav_t *nav, const double *x, const double *pos,
                      const double *azel, rtk_t *rtk, double *v, double *H,
                      double *var)
{
    gtime_t time=obs[0].time;
    double trop[3],std_trop[3],iono[MAXSAT],std_iono[MAXSAT];
    double sta_trop[1]={0.0}, sta_iono[MAXSAT], dtrp=0.0, dion[2]={0.0};
    int i,j,k,sat,nv=0;
    double el[MAXSAT]={0};
    char str[32];

    time2str(obs[0].time,str,2);
    /* constraint to external troposphere correction */
    if ((rtk->opt.tropopt==TROPOPT_EST||rtk->opt.tropopt==TROPOPT_ESTG)&&
        pppcorr_trop(&nav->pppcorr,time,pos,trop,std_trop,sta_trop)) {
        for (i=0;i<(rtk->opt.tropopt==TROPOPT_EST?1:3);i++) {
            if (std_trop[i]==0.0||x[j]==0.0) continue;
            j=ITT(&rtk->opt)+i;
            v[nv]=trop[i]-x[j];
            for (k=0;k<rtk->nx;k++) H[k+nv*rtk->nx]=k==j?1.0:0.0;
            var[nv]=SQR(0.65);
            trace(3,"%s trop [%d] res=%9.4f sig=%9.4f\n",str,i,
                  v[nv],sqrt(var[nv]));
            nv++;
        }
    }
    /* constraint to external ionosphere correction */
    for (i=0;i<n;i++) el[obs[i].sat-1]=azel[i*2+1];
    if (rtk->opt.ionoopt&&pppcorr_stec(&nav->pppcorr,time,pos,iono,std_iono,nav->ion_gps,sta_iono)) {
        for (i=0;i<n;i++) {
            sat=obs[i].sat;
            if (exc[i]||iono[sat-1]==0.0||x[j]==0.0) continue;
            j=II(sat,&rtk->opt);
            v[nv]=iono[sat-1]-x[j];
            for (k=0;k<rtk->nx;k++) H[k+nv*rtk->nx]=k==j?1.0:0.0;
            var[nv]=SQR(1);
            trace(3,"%s stec sat=%2d res=%9.4f sig=%9.4f el=%4.1f\n",str,sat,
                  v[nv],sqrt(var[nv]),el[sat-1]*R2D);
            nv++;
        }
    }
    trace(3,"%s local nv=%d\n",str,nv);

    return nv;
}
/* Temporal update of Doppler velocity */
static void udvel_ppp(rtk_t *rtk)
{
    double *F,*P,*FP,*x,*xp;
    int i,j,*ix,nx;
    /* generate valid state index */
    ix=imat(rtk->nx,1);
    for (i=nx=0;i<rtk->nx;i++) {
        if  (i<6||(rtk->x[i]!=0.0&&rtk->P[i+i*rtk->nx]>0.0)) ix[nx++]=i;
    }
    /* state transition of position/velocity */
    F=eye(nx); P=mat(nx,nx); FP=mat(nx,nx); x=mat(nx,1); xp=mat(nx,1);

    for (i=0;i<3;i++) {
        F[i+(i+3)*nx]=rtk->tt;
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
    free(ix); free(F); free(P); free(FP); free(x); free(xp);
}
/* temporal update of position -----------------------------------------------*/
static void udpos_ppp(rtk_t *rtk, const obsd_t *obs, int n,  double tt)
{
    double *F,*P,*FP,*x,*xp,pos[3],Q[9]={0},Qv[9],var=0.0;
    int i,j,*ix,nx;

    trace(3,"udpos_ppp:\n");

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
    }

    /* static ppp mode */
    if (rtk->opt.mode==PMODE_PPP_STATIC) {
        for (i=0;i<3;i++) {
            rtk->P[i*(1+rtk->nx)]+=SQR(rtk->opt.prn[5])*fabs(rtk->tt);
        }
        /* process noise added to only position */
//        Q[0]=Q[4]=SQR(rtk->opt.prn[5])*fabs(rtk->tt); Q[8]=SQR(rtk->opt.prn[6])*fabs(rtk->tt);
//        ecef2pos(rtk->x,pos);
//        covecef(pos,Q,Qv);
//        if (rtk->opt.prnadpt==0) {
//            for (i=0;i<3;i++) for (j=0;j<3;j++) {
//                rtk->P[i+j*nx]+=Qv[i+j*3];
//            }
//        }
//        else {
//            for (i=0;i<3;i++) for (j=0;j<3;j++) {
//                rtk->P[i+j*nx]+=rtk->Q[i+j*nx]*fabs(rtk->tt);
//            }
//        }
        return;
    }
    /* kinematic mode without dynamics, with Doppler aiding */
    if (!rtk->opt.dynamics) {
        for (i=0;i<3;i++) {
            initx(rtk,rtk->sol.rr[i],VAR_POS,i);
        }
        /* Doppler aiding time update */
        if (rtk->opt.doppler_vel) {
            for (i=3;i<6;i++) {
                initx(rtk,rtk->sol.rr[i],VAR_VEL,i);
            }
            udvel_ppp(rtk);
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
        for (i=6;i<9;i++) initx(rtk,1E-6,VAR_ACC,i);
        trace(2,"reset rtk position due to large variance: var=%.3f\n",var);
        return;
    }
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

/* temporal update of tropospheric parameters --------------------------------*/
static void udtrop(rtk_t *rtk, double tt)
{
    double pos[3],azel[]={0.0,PI/2.0},ztd,var;
    int i,j,k;

    trace(3,"udtrop  : tt=%.1f\n",tt);

    for (i=0;i<1;i++) {
        j=ITT(&rtk->opt);

        if (rtk->x[j]==0.0) {
            ecef2pos(rtk->sol.rr,pos);
            ztd=sbstropcorr(rtk->sol.time,pos,azel,&var);
            initx(rtk,ztd,var,j);

            if (rtk->opt.tropopt>=TROPOPT_ESTG) {
                for (j=i+1;j<i+3;j++) initx(rtk,1E-6,VAR_GRA,j);
            }
        }
        else {
            rtk->P[j+j*rtk->nx]+=SQR(rtk->opt.prn[2])*tt;
            if (rtk->opt.tropopt>=TROPOPT_ESTG) {
                for (k=0;k<2;k++) {
                    rtk->P[++j*(1+rtk->nx)]+=SQR(rtk->opt.prn[2]*0.3)*fabs(rtk->tt);
                }
            }
        }
    }
}
static int selfreqpair(const int sat, const prcopt_t *opt,const obsd_t *obs)
{
    int optf=opt->posopt[11];
    if (optf==POSL1) {
        return 0;
    }
    else {
        if ((satsys(sat,NULL))&(SYS_GAL)) {/* GAL */
            if(obs->L[2]!=0.0||obs->P[2]!=0.0) return 2;
            return 0;
        }
        if (optf==POSL1L2L5) return 1+2;
        if (optf==POSL1L5) return 2;
        if (optf==POSL1L5_L2&&obs->L[2]!=0.0&&obs->P[2]!=0.0) return 2;
        if (optf==POSL1L2) {
            if (obs->L[1]!=0.0||obs->P[1]!=0.0) return 1;
            return 0;
        }
        return 1;
    }
}
/* temporal update of ionospheric parameters ---------------------------------*/
static void udion(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav)
{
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
    /* Time update: Gauss-Markov */
    /* generate valid state index */
    if (rtk->opt.ionoopt==IONOOPT_EST_ADPT) {
        ki=rtk->opt.beta>0.0?exp(-fabs(rtk->tt)/rtk->opt.beta):1.0;
        ni=NI(&rtk->opt);

        if (rtk->opt.beta!=0.0) {
            ix=imat(ni,1);
            /* x=F*x*/
            for (i=nx=0;i<ni;i++) {
                j=II(i+1,&rtk->opt);
                rtk->x[j]*=(ki*rtk->tt);
                if ((rtk->x[j]!=0.0&&rtk->P[j+j*rtk->nx]>0.0)) ix[nx++]=j;
            }
            /* P=F'*P*F */
            if (nx) {
                F=eye(nx); x=mat(nx,1); P=mat(nx,nx); FP=mat(nx,nx);
                for (i=0;i<nx;i++) {
                    F[i+i*nx]+=(ki*rtk->tt);
                    x[i]=rtk->x[ix[i]];
                    for (j=0;j<nx;j++) {
                        P[i+j*nx]=rtk->P[ix[i]+ix[j]*rtk->nx];
                    }
                }
                matmul("NN",nx,nx,nx,1.0,F,P,0.0,FP);
                matmul("NT",nx,nx,nx,1.0,FP,F,0.0,P);
                for (i=0;i<nx;i++) {
                    for (j=0;j<nx;j++) {
                        rtk->P[ix[i]+ix[j]*rtk->nx]=P[i+j*nx];
                    }
                }
                free(ix); free(F); free(P); free(FP); free(x);
            }
        }
    }

    for (i=0;i<n;i++) {
        sat=obs[i].sat;
        j=II(sat,&rtk->opt);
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
            rtk->Q[j+j*rtk->nx] = 0.0;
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
            rtk->P[j+j*rtk->nx]+=SQR(rtk->opt.prn[1]/sinel)*fabs(rtk->tt);
//            rtk->P[j+j*rtk->nx]+=qi*fabs(rtk->tt);
        }
    }
}
/* detect cycle slip by LLI --------------------------------------------------*/
static void detslp_ll(rtk_t *rtk, const obsd_t *obs, int n)
{
    int i,j;

    for (i=0;i<n&&i<MAXOBS;i++) for (j=0;j<rtk->opt.nf;j++) {
            if (obs[i].L[j]==0.0||!(obs[i].LLI[j]&3)) continue;

            trace(2,"detslp_ll: slip detected sat=%2d f=%d\n",obs[i].sat,j+1);

            rtk->ssat[obs[i].sat-1].slip[j]=1;
        }
}

/* L1/L2 geometry-free phase measurement -------------------------------------*/
static double gfmeasL1L2(const obsd_t *obs, const nav_t *nav)
{
    double freq1,freq2;

    freq1=sat2freq(obs->sat,obs->code[0],nav);
    freq2=sat2freq(obs->sat,obs->code[1],nav);
    if (freq1==0.0||freq2==0.0||obs->L[0]==0.0||obs->L[1]==0.0) return 0.0;
    return (obs->L[0]/freq1-obs->L[1]/freq2)*CLIGHT;
}
/* L1/L5 geometry-free phase measurement -------------------------------------*/
static double gfmeasL1L5(const obsd_t *obs, const nav_t *nav)
{
    double freq1,freq2;
    freq1=sat2freq(obs->sat,obs->code[0],nav);
    freq2=sat2freq(obs->sat,obs->code[2],nav);
    if (freq1==0.0||freq2==0.0||obs->L[0]==0.0||obs->L[2]==0.0) return 0.0;
    return (obs->L[0]/freq1-obs->L[2]/freq2)*CLIGHT;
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
/* detect cycle slip by geometry free phase jump -----------------------------*/
static void detslp_gf(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav)
{
    double g0,g1;
    int i;

    trace(3,"detslip_gf_L1_L2\n");

    /* slip detection for L1-L2 gf  */
    for (i=0;i<n&&i<MAXOBS;i++) {
        if ((g1=gfmeasL1L2(obs+i,nav))==0.0) continue;
        g0=rtk->ssat[obs[i].sat-1].gf[0];
        rtk->ssat[obs[i].sat-1].gf[0]=g1;
        if (g0!=0.0&&fabs(g1-g0)>rtk->opt.thresslip) {
            trace(2,"detslip_gf_L1_L2: slip detected sat=%2d gf=%8.3f->%8.3f\n",
                  obs[i].sat,g0,g1);
            rtk->ssat[obs[i].sat-1].slip[0]|=1;
            rtk->ssat[obs[i].sat-1].slip[1]|=1;
        }
    }

    trace(3,"detslip_gf_L1_L5\n");

    /* slip detection for L1-L5 gf  */
    if (rtk->opt.nf<=2) return;
    for (i=0;i<n&&i<MAXOBS;i++) {
        if ((g1=gfmeasL1L5(obs+i,nav))==0.0) continue;
        g0=rtk->ssat[obs[i].sat-1].gf[1];
        rtk->ssat[obs[i].sat-1].gf[1]=g1;
        if (g0!=0.0&&fabs(g1-g0)>rtk->opt.thresslip) {
            trace(2,"detslip_gf_L1_L5: slip detected sat=%2d gf=%8.3f->%8.3f\n",
                  obs[i].sat,g0,g1);
            rtk->ssat[obs[i].sat-1].slip[0]|=1;
            rtk->ssat[obs[i].sat-1].slip[2]|=1;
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
static int searchosb(const gtime_t obs_time, const nav_t *nav, osb_t *osb)
{
    int i,j,k,index;
    /* binary search */
    for (i=0,j=nav->nosb-1;i<j;) {
        k=(i+j)/2;
        if (timediff(nav->osb[k].ts,obs_time)<0.0) i=k+1; else j=k;
    }
    index=i<=0?0:i-1;

    osb->ts = nav->osb[index].ts; osb->te = nav->osb[index].te;
    for (i=0;i<MAXSAT;i++) {
        for (j=0;j<MAXDCB;j++) {
            osb->c_osb[i][j]=nav->osb[index].c_osb[i][j];
            osb->l_osb[i][j]=nav->osb[index].l_osb[i][j];
        }
    }
    return 1;
}
/* antenna corrected measurements --------------------------------------------*/
static void corr_meas(const obsd_t *obs, const nav_t *nav, const double *azel,
                      const prcopt_t *opt, const double *dantr,
                      const double *dants, double phw, double *L, double *P,
                      double *Lc, double *Pc)
{
    char satid[8],*tstr=time_str(obs->time, 3);
    double freq[NFREQ]={0},C1,C2,cb,pb,mp_corr;
    int i,ix=0,frq,frq2,bias_ix,sys=satsys(obs->sat,NULL),ssrcode=CODE_NONE;
    osb_t *osb_ptr = (osb_t *)malloc(sizeof(osb_t)); /* for rover and base */

    satno2id(obs->sat, satid);
    for (i=0;i<opt->nf;i++) {
        L[i]=P[i]=cb=pb=mp_corr=0.0;
        /* skip if low SNR or missing observations */
        freq[i]=sat2freq(obs->sat,obs->code[i],nav);
        if (freq[i]==0.0||obs->L[i]==0.0||obs->P[i]==0.0) continue;
        if (testsnr(0,0,azel[1],obs->SNR[i]*SNR_UNIT,&opt->snrmask)) continue;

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
            if((cb==0.0) && (ssrcode != CODE_NONE)) {
                if(nav->ssr[obs->sat-1].cbias[ssrcode-1]!=0.0) cb=nav->ssr[obs->sat-1].cbias[ssrcode-1];
                if(nav->ssr[obs->sat-1].pbias[ssrcode-1]!=0.0) pb=nav->ssr[obs->sat-1].pbias[ssrcode-1];
            }
            if(cb!=0.0) {
                P[i]+=cb;
                trace(3,"corr_meas cbias %s %s obscode=%2d ssrcode=%2d cbias=%7.3f\n",
                      tstr,satid,obs->code[i],ssrcode,cb);
            }
            if(pb!=0.0) {
                /* Note, In reference IS-QZSS-MDC-001 sction 5.5.3.3,
                   it is also additive in code bias,
                   but for compatibility with conventional processing,
                   negative values are retained and subtracted. */
                L[i]-=pb;
                trace(3,"corr_meas pbias %s %s obscode=%2d ssrcode=%2d pbias=%7.3f\n",
                      tstr,satid,obs->code[i],ssrcode,pb);
            }
        }
        else { /* apply code bias corrections from CNES OSB file */
            ix = osb2list(sys, obs->code[i]);
            if (ix>=0&&searchosb(obs[0].time,nav,osb_ptr)) {
                if (osb_ptr->c_osb[obs->sat-1][ix]!=0.0) cb = osb_ptr->c_osb[obs->sat-1][ix];
                if (osb_ptr->l_osb[obs->sat-1][ix]!=0.0) pb = osb_ptr->l_osb[obs->sat-1][ix];
                if (cb!=0.0) {
                    P[i]-=cb;
                    trace(3,"corr_meas cbias %s %s obscode=%2d cbias=%7.3f\n",
                          tstr,satid,obs->code[i],cb);
                }
                if (pb!=0.0) {
                    L[i]-=pb;
                    trace(3,"corr_meas pbias %s %s obscode=%2d pbias=%7.3f\n",
                          tstr,satid,obs->code[i],pb);
                }
            }
        }
    }
    /* choose freqs for iono-free LC */
    *Lc=*Pc=0.0;
    frq2=L[1]==0?2:1;  /* if L[1]==0, try L[2] */
    if (freq[0]==0.0||freq[frq2]==0.0) return;
    C1= SQR(freq[0])/(SQR(freq[0])-SQR(freq[frq2]));
    C2=-SQR(freq[frq2])/(SQR(freq[0])-SQR(freq[frq2]));

    if (L[0]!=0.0&&L[frq2]!=0.0) *Lc=C1*L[0]+C2*L[frq2];
    if (P[0]!=0.0&&P[frq2]!=0.0) *Pc=C1*P[0]+C2*P[frq2];
    free(osb_ptr);
}
/* temporal update of phase biases -------------------------------------------*/
static void udbias_ppp(rtk_t *rtk, double tt, const obsd_t *obs, int n,
                       const nav_t *nav)
{
    double offset,lami,clk_jump,pos[3]={0};
    double *bias,freq1,freq2,freq3,ion,com_bias;
    double L[NFREQ],P[NFREQ],Lc,Pc,dantr[NFREQ]={0},dants[NFREQ]={0};
    int i,j,f,slip[MAXOBS]={0},nf=NF(&rtk->opt),reset,isat;

    trace(3,"udbias  : n=%d\n",n);

    /* handle day-boundary clock jump */
    if (rtk->opt.posopt[5]) {
        clk_jump=ROUND(time2gpst(obs[0].time,NULL)*10)%864000==0;
    }

    for (i=0;i<MAXSAT;i++) for (j=0;j<rtk->opt.nf;j++) {
            rtk->ssat[i].slip[j]=0;
//            rtk->ssat[i].pbreset[j]=0;
        }

    /* detect cycle slip by LLI */
    detslp_ll(rtk,obs,n);

    /* detect cycle slip by geometry-free phase jump */
    detslp_gf(rtk,obs,n,nav);

    /* detect slip by Melbourne-Wubbena linear combination jump */
    detslp_mw(rtk,obs,n,nav);

    ecef2pos(rtk->sol.rr,pos);

    for (f=0;f<nf;f++) {
        /* reset phase-bias if expire obs outage counter */
        for (i=0;i<MAXSAT;i++) {

            reset=++rtk->ssat[i].outc[f]>(unsigned int)rtk->opt.maxout;

            if (rtk->opt.modear==ARMODE_INST&&rtk->x[IB(i+1,f,&rtk->opt)]!=0.0) {
                initx(rtk,0.0,0.0,IB(i+1,f,&rtk->opt));
            }
            else if (reset&&rtk->x[IB(i+1,f,&rtk->opt)]!=0.0) {
                /* reset udbias */
                initx(rtk,0.0,0.0,IB(i+1,f,&rtk->opt));
                trace(3,"udbias : obs outage counter overflow (sat=%3d L%d n=%5d)\n",
                      i+1,f+1,rtk->ssat[i].outc[f]);
            }
            if (rtk->opt.modear!=ARMODE_INST&&reset) {
                rtk->ssat[i].lock[f]=-rtk->opt.minlock;
            }
        }

        /* reset phase-bias if detecting cycle slip */
        for (i=0;i<n&&i<MAXOBS;i++) {
            j = IB(obs[i].sat,f,&rtk->opt);
            rtk->P[j+j*rtk->nx] += rtk->opt.prn[0]*rtk->opt.prn[0]*tt;
            slip[i] = rtk->ssat[obs[i].sat-1].slip[f];
            if (rtk->opt.ionoopt==IONOOPT_IFLC) slip[i]|=rtk->ssat[obs[i].sat-1].slip[1];
            if (rtk->opt.modear==ARMODE_INST||!(slip[i]&1)) continue;
            if (!(slip[i]&1)) continue;
            rtk->x[j] = 0.0;
            rtk->ssat[obs[i].sat-1].lock[f] = -rtk->opt.minlock;
        }
        bias=zeros(n,1);

        for (i=j=0,offset=0.0;i<n;i++) {
            /* Ionospheric calculation using L1,L2 */
            ion = 0.0;
            freq1 = sat2freq(obs[i].sat,obs[i].code[0],nav);
            freq2 = sat2freq(obs[i].sat,obs[i].code[1],nav);
            if (freq1!=0.0&&freq2!=0.0&&obs[i].P[0]!=0.0&&obs[i].P[1]!=0.0) {
                ion = (obs[i].P[0]-obs[i].P[1])/(1.0-SQR(freq1/freq2));
            }
            corr_meas(obs+i,nav,rtk->ssat[obs[i].sat-1].azel,&rtk->opt,dantr,dants,
                      0.0,L,P,&Lc,&Pc);
            freq3 = sat2freq(obs[i].sat,obs[i].code[f],nav);
            if (L[f]==0.0||P[f]==0.0||freq3==0.0) continue;

            bias[i]=L[f]-P[f]+2.0*ion*SQR(freq1/freq3);

            /* offset = sum of (bias - phase-bias) for all valid sats in meters */
            if (rtk->x[IB(obs[i].sat,f,&rtk->opt)]!=0.0) {
                offset+=bias[i]-rtk->x[IB(obs[i].sat,f,&rtk->opt)]*CLIGHT/freq3;
                j++;
            }
        }

        com_bias = j>0?offset/j:0;
        /* set initial states of phase-bias */
        for (i=0;i<n;i++) {
            isat=obs[i].sat;
            if (bias[i]==0.0||(rtk->x[IB(isat,f,&rtk->opt)]!=0.0&&!slip[i])) continue;
            trace(3,"set initial states of phase-bias, sat=%2d f=%2d\n",obs[i].sat,f+1);
            freq3 = sat2freq(obs[i].sat,obs[i].code[f],nav);
            initx(rtk,(bias[i]-com_bias)*freq3/CLIGHT,VAR_BIAS,IB(obs[i].sat,f,&rtk->opt));
            rtk->ssat[isat-1].lock[f]=-rtk->opt.minlock;
        }
        free(bias);
    }
}
/* temporal update of states --------------------------------------------------*/
static void udstate_ppp(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav)
{
    double tt=fabs(rtk->tt),bl;

    trace(3,"udstate_ppp: n=%d tt=%f \n",n,tt);

    /* temporal update of position */
    udpos_ppp(rtk,obs,n,tt);

    /* temporal update of tropospheric parameters */
    if (rtk->opt.tropopt>=TROPOPT_EST) {
        udtrop(rtk,tt);
    }

    /* temporal update of ionospheric parameters */
    if (rtk->opt.ionoopt>=IONOOPT_EST) {
        bl=BASELEN; /* baseline length*/
        udion(rtk,obs,n,nav);
    }

    /* temporal update of phase-bias */
    udbias_ppp(rtk,tt,obs,n,nav);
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
        matcpy(trp,x+ITT(opt),opt->tropopt==TROPOPT_EST?1:3,1);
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
    if (opt->ionoopt==IONOOPT_EST) {
        *dion=x[II(sat,opt)];
        *var=0.0;
        return 1;
    }
    if (opt->ionoopt==IONOOPT_IFLC) {
        *dion=*var=0.0;
        return 1;
    }
    return 0;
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
    /* transfer from IF apc to CoM, then to single frequency apc */
    const pcv_t *pcv=nav->pcvs+sat-1;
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
    else if (sys==SYS_CMP) { /* Should be B1I-B3I */
        freq[0]=FREQ1_CMP;
        freq[1]=FREQ3_CMP;
        if (pcv->off[1][0]==0&&pcv->off[1][1]==0&&pcv->off[1][2]==0) return stat;
    }
    else if (sys==SYS_IRN) { /* L5-S */
        freq[0]=FREQL5;
        freq[1]=FREQs;
    }
    else return stat;
    ix = antix(obs_freq, sys);
    if (ix<0) return stat;

    C1= SQR(freq[0])/(SQR(freq[0])-SQR(freq[1]));
    C2=-SQR(freq[1])/(SQR(freq[0])-SQR(freq[1]));
    if (sys!=SYS_CMP) {
        if (pcv->off[0][0]==0.0&&pcv->off[0][1]==0.0&&pcv->off[0][2]==0.0) return stat;
        if (pcv->off[1][0]==0.0&&pcv->off[1][1]==0.0&&pcv->off[1][2]==0.0) return stat;
        for (i=0;i<3;i++) {
            /* iono-free LC */
            dant1=pcv->off[0][0]*ex[i]+pcv->off[0][1]*ey[i]+pcv->off[0][2]*ez[i];
            dant2=pcv->off[1][0]*ex[i]+pcv->off[1][1]*ey[i]+pcv->off[1][2]*ez[i];
            dant_com[i]=C1*dant1+C2*dant2; /* CoM */
        }
    }
    else {
        for (i=0;i<3;i++) {
            /* B3I */
            dant2=pcv->off[1][0]*ex[i]+pcv->off[1][1]*ey[i]+pcv->off[1][2]*ez[i];
            dant_com[i]=dant2;/* CoM */
        }
    }
    /* From CoM to APC */
    if (pcv->off[ix][0]==0&&pcv->off[ix][1]==0&&pcv->off[ix][2]==0) return stat;
    for (i=0;i<3;i++) {
        dant2=pcv->off[ix][0]*ex[i]+pcv->off[ix][1]*ey[i]+pcv->off[ix][2]*ez[i];
        dant_apc[i]=dant2;/* APC */
    }
    for (i=0;i<3;i++) dant[i]=dant_apc[i]-dant_com[i];
    stat = 1;
    return stat;
}
/* troposphere model -----------------------------------------------------------
* compute tropospheric delay by standard atmosphere and saastamoinen model
* args   : gtime_t time     I   time
*          double *pos      I   receiver position {lat,lon,h} (rad,m)
*          double *azel     I   azimuth/elevation angle {az,el} (rad)
*          double humi      I   relative humidity
*          double *zwd      O   wet delay
* return : tropospheric delay (m) (hydrostatic)
*-----------------------------------------------------------------------------*/
static double tropmodel2(gtime_t time, const double *pos, const double *azel,
                         double humi, double *zwd)
{
    const double temp0=15.0; /* temperature at sea level */
    double hgt,pres,temp,e,z,trph,trpw;

    if (pos[2]<-100.0||1E4<pos[2]||azel[1]<=0) return 0.0;

    /* standard atmosphere */
    hgt=pos[2]<0.0?0.0:pos[2];

    pres=1013.25*pow(1.0-2.2557E-5*hgt,5.2568);
    temp=temp0-6.5E-3*hgt+273.16;
    e=6.108*humi*exp((17.15*temp-4684.0)/(temp-38.45));

    /* saastamoinen model */
    z=PI/2.0-azel[1];
    trph=0.0022768*pres/(1.0-0.00266*cos(2.0*pos[0])-0.00028*hgt/1E3)/cos(z);
    trpw=0.002277*(1255.0/temp+0.05)*e/cos(z);
    *zwd=trpw;
    return trph;
}
/* number of estimated states ------------------------------------------------*/
extern int ppprtknx(const prcopt_t *opt)
{
    return NX(opt);
}
static void satantoff_ppp(gtime_t time, const double *rs, int sat, const nav_t *nav,
                          double obs_freq, double *dant)
{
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

    ix = antix(obs_freq, sys);
    if (ix<0) return;

    for (i=0;i<3;i++) {
        dant2=pcv->off[ix][0]*ex[i]+pcv->off[ix][1]*ey[i]+pcv->off[ix][2]*ez[i];
        dant[i]=dant2;/* APC */
    }
}
/* phase and code residuals --------------------------------------------------*/
static int zdres(const obsd_t *obs, int n, const double *rs, const double *dts,
                 const double *var_rs, const int *svh, int *exc, const nav_t *nav, const double *x, double *y,
                 double *e, double *azel, double *pos, rtk_t *rtk)
{
    prcopt_t *opt=&rtk->opt;
    double meas,r,cdtr,bias,C=0.0,rr[3],dtdx[3],L[NFREQ],P[NFREQ],Lc,Pc;
    double var[MAXOBS*2],dtrp=0.0,dion=0.0,vart=0.0,vari=0.0,dcb,freq,rel_s=0.0;
    double dantr[NFREQ]={0},dants[NFREQ]={0},dr[3]={0};
    double ve[MAXOBS*2*NFREQ]={0},vmax=0,*rs_,r_;
    double vs[3], vr[3], rate, sig, cdtrr; /* satellite velocity relative to receiver */
    double m_h,m_w,zhd,zwd,zazel[]={0.0,90.0*D2R};
    char str[32];
    int ne=0,obsi[MAXOBS*2*NFREQ]={0},frqi[MAXOBS*2*NFREQ],maxobs,maxfrq,rej;
    int i,j,k,sat,sys,nv=0,nx=rtk->nx,stat=1,frq,ff,nd=0,nf=NF(opt);

    time2str(obs[0].time,str,2);
    rs_ = mat(6,n);
    if (opt->sateph==EPHOPT_PRECCOM) {
        for (i=0;i<n;i++) {
            for (j=0;j<6;j++) rs_[j+i*6]=rs[j+i*6];
        }
    }

    for (i=0;i<MAXSAT;i++) for (j=0;j<opt->nf;j++) rtk->ssat[i].vsat[j]=0;

    /* earth tides correction */
    if (opt->tidecorr) {
        tidedisp(gpst2utc(obs[0].time),rtk->x,opt->tidecorr==1?1:7,&nav->erp,
                 opt->odisp[0],dr);
        for (i=0;i<3;i++) rr[i]=x[i]+dr[i];
    }
    trace(3,"zdres   : n=%d rr=%.2f %.2f %.2f\n",n,rr[0], rr[1], rr[2]);

    for (i=0;i<(n*nf*2+n);i++) y[i] = 0.0;
//    for (i=0;i<3;i++) vr[i]=x[i+3]; // Receiver velocity
    ecef2pos(rr,pos);

    for (i=0;i<n&&i<MAXOBS;i++) {
        sat=obs[i].sat;

        /* compute geometric-range and azimuth/elevation angle */
        if ((r=geodist(rs+i*6,rr,e+i*3))<=0.0||
            satazel(pos,e+i*3,azel+i*2)<opt->elmin||opt->sateph==EPHOPT_PRECCOM?0:(obs[i].D[0]==0.0)) {
            exc[i]=1;
            continue;
        }
        if (!(sys=satsys(sat,NULL))||!rtk->ssat[sat-1].vs||
            satexclude(sat,var_rs[i],svh[i],opt)||exc[i]) {
            exc[i]=1;
            continue;
        }

        /* adjust range for satellite clock-bias */
        r+=-CLIGHT*dts[i*2];

        /* troposphere delay model (total delay) */
        zhd=tropmodel2(obs[0].time,pos,zazel,0.0,&zwd);
        m_h=tropmapf(obs[i].time,pos,azel+i*2,&m_w);
        dtrp=m_h*zhd+m_w*zwd;
        r+=dtrp;

        /* satellite and receiver antenna model */
        if (opt->posopt[0]) satantpcv(rs+i*6,rr,nav->pcvs+sat-1,dants);
        antmodel(opt->pcvr,opt->antdel[0],azel+i*2,opt->posopt[1],dantr);

        /* phase windup model */
        if (!model_phw(rtk->sol.time,sat,nav->pcvs[sat-1].type,
                       opt->posopt[2]?2:0,rs+i*6,rr,&rtk->ssat[sat-1].phw)) {
            continue;
        }

        /* corrected phase and code measurements */
        corr_meas(obs+i,nav,azel+i*2,&rtk->opt,dantr,dants,rtk->ssat[sat-1].phw,L,P,&Lc,&Pc);

        /* Shapiro correction */
        rel_s = shapiro(rs+i*6,rr);
        r-=rel_s;

        /* calc undifferenced phase/code residual for satellite */
        nd = rtk->opt.doppler_vel?3:2;
        for (j=0;j<nd*NF(opt);j++) {
            ff=j%NF(opt); /* 0=FREQ1, 1=FREQ2, 2=FREQ3 */
            if (opt->ionoopt==IONOOPT_IFLC) {
                if ((meas=ff==0?Lc:Pc)==0.0) continue;
            }
            else {
                /* Both L and P should be available */
                if ((meas=j<NF(opt)?L[ff]:P[ff])==0.0) continue;

                if ((freq=sat2freq(sat,obs[i].code[ff],nav))==0.0) continue;

                double dant=0,dant_apc[3]={0};
                if (opt->sateph==EPHOPT_PRECCOM) {
                    satantoff_ppp(obs[i].time,rs_+i*6,sat,nav,freq,dant_apc);
                    for (k=0;k<3;k++) rs_[k+i*6]+=dant_apc[k];
                    r_ = geodist(rs_+i*6,rr,e);
                    r_+= (-CLIGHT*dts[i*2]+dtrp-rel_s);
                }
            }
            /* L1 L2 L3 P1 P2 P3 (D1, opt out) */
            y[NF(opt)*i*nd+j] = meas- opt->sateph==EPHOPT_PRECCOM?r_:r;
        }
        nv+=NF(opt)*nd;
    }
    return nv;
}
static int validobs(int i, int f, int nf, int nd, double *y)
{
    return y[f+i*nf*nd] != 0.0 && (f<nf || (y[f-nf+i*nf*nd] != 0.0));
}
static void ddcov(const int *nb, int n, const double *Ri, const double *Rj,
                  int nv, double *R)
{
    int i,j,k=0,b;

    for (i=0;i<nv*nv;i++) R[i] = 0.0;
    for (b=0;b<n;k+=nb[b++]) {
        for (i=0;i<nb[b];i++) {
            for (j=0;j<nb[b];j++) {
                R[k+i+(k+j)*nv] = Ri[k+i]+((i==j) ? Rj[k+i] : 0.0);
            }
        }
    }
}
/* precise tropspheric model -------------------------------------------------*/
static double prectrop2(gtime_t time, const double *pos, int r,
                        const double *azel, const prcopt_t *opt,
                        const double *x, double *dtdx)
{
    double m_w=0.0,cotz,grad_n,grad_e;
    int i=ITT(opt);

    /* wet mapping function */
    tropmapf(time,pos,azel,&m_w);

    if (opt->tropopt>=TROPOPT_ESTG&&azel[1]>0.0) {

        /* m_w=m_0+m_0*cot(el)*(Gn*cos(az)+Ge*sin(az)): ref [6] */
        cotz=1.0/tan(azel[1]);
        grad_n=m_w*cotz*cos(azel[0]);
        grad_e=m_w*cotz*sin(azel[0]);
        m_w+=grad_n*x[i+1]+grad_e*x[i+2];
        dtdx[1]=grad_n*x[i];
        dtdx[2]=grad_e*x[i];
    }
    else dtdx[1]=dtdx[2]=0.0;
    dtdx[0]=m_w;
    return m_w*x[i];
}
/* single-differenced phase/code residuals -----------------------------------*/
static int sdres(rtk_t *rtk, const nav_t *nav, const double *x,
                 const obsd_t *obs, double *y, const double *e,
                 double *azel, int n, double *v, double *H, double *R, const double *var_rs,
                 int *vflg, const int *exc, int niter)
{
    prcopt_t *opt=&rtk->opt;
    double pos[3],lami,lamj,*Ri,*Rj,*Hi=NULL;
    double *tropu,*im,*dtdxu,didxi=0.0,didxj=0.0,fi,fj,freq1,freq2;
    static int refsat[NFREQ*2*MAXREF*6+1]={0};
    int i,j,ii,ij,k,m,l,f,ff,nv=0,nb[NFREQ*6*2+1]={0},b=0,sati,satj,sysi,sysj,sys,nf=NF(opt);
    int flg=0,code,nd;

    trace(3,"sdres   :niter=%2d nx=%d n=%d\n",niter,rtk->nx,n);
    im=mat(n,1);tropu=mat(n,1);dtdxu=mat(n,3);Ri=mat(n*nf*2*2,1);Rj=mat(n*nf*2*2,1);
    ecef2pos(x,pos);

    for (i=0;i<MAXSAT;i++) {
        for (j=0;j<NFREQ;j++) for (k=0;k<NRES;k++) rtk->ssat[i].resp[j][k]=rtk->ssat[i].resc[j][k]= 0.0;
    }
    /* compute factors of ionospheric and tropospheric delay */
    for (i=0;i<n;i++) {
        if (opt->ionoopt>=IONOOPT_EST) {
            im[i]=ionmapf(pos,azel+i*2);
        }
        if (opt->tropopt>=TROPOPT_EST) {
            tropu[i]=prectrop2(rtk->sol.time,pos,0,azel+i*2,opt,x,dtdxu+i*3);
        }
    }

    for (m=0;m<6;m++) { /* m=0:gps/qzs/sbs,1:glo,2:gal,3:bds,4:qzs */
        for (j=l=0;j<n;j++) {
            sati=obs[j].sat;
            sys=satsys(obs[j].sat,NULL);
            if (!test_sys(sys,m,opt->qzsmodear)||exc[j]) continue;
            l++;
        }
        nd = rtk->opt.doppler_vel?3:2;
        for (f=opt->mode>PMODE_DGPS?0:nf;f<nf*nd;f++) { /* freq*(phase+code) */
            /* search reference satellite with highest elevation, i: ref */
            for (i=-1,j=0;j<n;j++) {
                flg=0;
                sati = obs[j].sat;
                sysi = satsys(obs[j].sat,NULL);
                if (!test_sys(sysi,m,opt->qzsmodear)) continue;
                /* TODO: need look */
                if (niter>0) {
                    for (k=0;k<niter;k++) {
                        if (refsat[NFREQ*2*MAXREF*m+NFREQ*2*k+f]==sati) flg=1;
                    }
                    if (flg==1) continue;
                }
                if (!validobs(j,f,nf,nd,y)) continue; /* check [L1,P1],[L2,P2],[L3,P3] */
                if (opt->qzsmodear==2&&opt->posopt[8]&&sysi==SYS_QZS) continue;
//                if (l>1&&(timediff(obs[0].time,nav->ssr[sati-1].t0[1])>=5.0)) continue;
//                if (l>1) continue;
                if (i<0||azel[1+j*2]>=azel[1+i*2]) i=j;
            }
            if (i<0) continue;

            sati = obs[i].sat;
            /* TODO: need look */
            refsat[NFREQ*2*MAXREF*m+NFREQ*2*niter+f]=sati;
            if (niter>0) {
                trace(2,"refsat changed %s L%d sat=%2d -> %2d\n",time_str(rtk->sol.time,0),
                      f%nf+1,refsat[NFREQ*MAXREF*2*m+NFREQ*2*(niter-1)+f],
                      refsat[NFREQ*MAXREF*2*m+NFREQ*2*niter+f]);
            }

            /* make single difference */
            for (j=0;j<n;j++) {
                if (i==j) continue; /* i: reference sat */
                satj = obs[j].sat;
                sysi = satsys(sati,NULL);
                sysj = satsys(satj,NULL);
                if (!test_sys(sysj,m,opt->qzsmodear)||exc[i]) continue;
                if (!validobs(j,f,nf,nd,y)) continue;

                ff = f%nf;
                freq1 = sat2freq(sati,obs[i].code[ff],nav);
                freq2 = sat2freq(satj,obs[j].code[ff],nav);
                if (freq1==0.0 || freq2==0.0) continue;

                if (H) {
                    Hi=H+nv*rtk->nx;
                    for (k=0;k<rtk->nx;k++) Hi[k]=0.0;
                }

                /* single difference residual */
                v[nv]=y[f+i*nf*nd]-y[f+j*nf*nd];

                if (H) {
                    for (k=0;k<3;k++) Hi[k]=-e[k+i*3]+e[k+j*3];
                }

                /* single-differenced ionospheric delay term */
                if (opt->ionoopt==IONOOPT_EST||opt->ionoopt==IONOOPT_EST_ADPT) {
                    fi=FREQL1/freq1; fj=FREQL1/freq2;
                    didxi=(f<nf?-1.0:1.0)*fi*fi*im[i];
                    didxj=(f<nf?-1.0:1.0)*fj*fj*im[j];
                    ii = II(sati,opt);
                    ij = II(satj,opt);
                    v[nv]-=didxi*x[ii]-didxj*x[ij];
                    if (H) {
                        Hi[ii]= didxi;
                        Hi[ij]=-didxj;
                    }
                }

                /* single-differenced tropospheric delay term */
                if (opt->tropopt==TROPOPT_EST||opt->tropopt==TROPOPT_ESTG) {
                    v[nv]-=(tropu[i]-tropu[j]);
                    for (k=0;k<(opt->tropopt<TROPOPT_ESTG?1:3);k++) {
                        if (!H) continue;
                        Hi[ITT(opt)+k]= (dtdxu[k+i*3]-dtdxu[k+j*3]);
                    }
                }
                /* single differenced phase-bias term */
                if (f<nf) {
                    v[nv] -= x[IB(sati,f,opt)]*CLIGHT/freq1-x[IB(satj,f,opt)]*CLIGHT/freq2;
                    if (H) {
                        Hi[IB(sati,f,opt)] = CLIGHT/freq1;
                        Hi[IB(satj,f,opt)] = -CLIGHT/freq2;
                    }
                }
                if (f<nf) { /* phase */
                    rtk->ssat[satj-1].resc[f][1] = v[nv];
                    Ri[nv] = varerr(sati,sysi,azel[1+i*2],
                                    SNR_UNIT*rtk->ssat[sati-1].snr_rover[ff],0,opt,obs+i)+var_rs[i];
                    Rj[nv] = varerr(satj,sysj,azel[1+j*2],
                                    SNR_UNIT*rtk->ssat[satj-1].snr_rover[ff],0,opt,obs+j)+var_rs[j];
                }
                else { /* code */
                    rtk->ssat[satj-1].resp[f-nf][1] = v[nv];
                    Ri[nv] = varerr(sati,sysi,azel[1+i*2],
                                    SNR_UNIT*rtk->ssat[sati-1].snr_rover[ff],1,opt,obs+i)+var_rs[i];
                    Rj[nv] = varerr(satj,sysj,azel[1+j*2],
                                    SNR_UNIT*rtk->ssat[satj-1].snr_rover[ff],1,opt,obs+j)+var_rs[j];
                }
                /* set valid data flags */
                if (f<nf) rtk->ssat[sati-1].vsat[f]=rtk->ssat[satj-1].vsat[f]=1;

                vflg[nv++] = (sati<<16)|(satj<<8)|((f<nf?0:1)<<4)|(f%nf);
                nb[b]++;
            }
            b++;
        }
    }

    /* measurement error covariance */
    ddcov(nb,b,Ri,Rj,nv,R);

    free(Ri);free(Rj);free(im);free(tropu);free(dtdxu);

    return nv;
}
/* phase and code residuals --------------------------------------------------*/
static int ppprtk_res(int post, const obsd_t *obs, int n, const double *rs,
                   const double *dts, const double *var_rs, const int *svh,
                   const double *dr, int *exc, const nav_t *nav,
                   const double *x, rtk_t *rtk, double *v, double *H, double *R,
                   double *azel, int *vflg)
{
    prcopt_t *opt=&rtk->opt;
    int nv=0,zd_nv,i,j,k,m,f,sysi,nb[5]={0},b=0,nf=NF(&rtk->opt),frq,code,nx=rtk->nx,ntrp=opt->tropopt>=TROPOPT_ESTG?3:1;
    double *y,*var,*e,*mw,*gamma,*lam,*Ri,*Rj,rr[3],pos[3]={0.0};
    char str[32];
    y=zeros(nf*2,n); var=zeros(nf*2,n);e=zeros(3,n);mw=zeros(1*ntrp,n);lam=zeros(nf,n);gamma=zeros(nf*2,n);
    Ri=zeros(n,nf*2);Rj=zeros(n,nf*2);

    time2str(obs[0].time,str,2);

    zd_nv = zdres(obs,n,rs,dts,var_rs,svh,exc,nav,x,y,e,azel,pos,rtk);

    if (!zd_nv) return 0;

    nv += sdres(rtk,nav,x,obs,y,e,azel,n,v,H,R,var_rs,vflg,exc,post);

    if (!post&&opt->ionocorr) {
        nv+=const_corr(obs,n,exc,nav,x,pos,azel,rtk,v+nv,H+nv*rtk->nx,var+nv);
    }

    return nv;
}
/* precise positioning ---------------------------------------------------------
* input observation data and navigation message, compute rover position by
* precise positioning
* args   : rtk_t *rtk       IO  rtk control/result struct
*            rtk->sol       IO  solution
*                .time      O   solution time
*                .rr[]      IO  rover position/velocity
*                               (I:fixed mode,O:single mode)
*                .dtr[0]    O   receiver clock bias (s)
*                .dtr[1]    O   receiver glonass-gps time offset (s)
*                .Qr[]      O   rover position covarinace
*                .stat      O   solution status (SOLQ_???)
*                .ns        O   number of valid satellites
*                .age       O   age of differential (s)
*                .ratio     O   ratio factor for ambiguity validation
*            rtk->rb[]      IO  base station position/velocity
*                               (I:relative mode,O:moving-base mode)
*            rtk->nx        I   number of all states
*            rtk->na        I   number of integer states
*            rtk->ns        O   number of valid satellite
*            rtk->tt        O   time difference between current and previous (s)
*            rtk->x[]       IO  float states pre-filter and post-filter
*            rtk->P[]       IO  float covariance pre-filter and post-filter
*            rtk->xa[]      O   fixed states after AR
*            rtk->Pa[]      O   fixed covariance after AR
*            rtk->ssat[s]   IO  sat(s+1) status
*                .sys       O   system (SYS_???)
*                .az   [r]  O   azimuth angle   (rad) (r=0:rover,1:base)
*                .el   [r]  O   elevation angle (rad) (r=0:rover,1:base)
*                .vs   [r]  O   data valid single     (r=0:rover,1:base)
*                .resp [f]  O   freq(f+1) pseudorange residual (m)
*                .resc [f]  O   freq(f+1) carrier-phase residual (m)
*                .vsat [f]  O   freq(f+1) data vaild (0:invalid,1:valid)
*                .fix  [f]  O   freq(f+1) ambiguity flag
*                               (0:nodata,1:float,2:fix,3:hold)
*                .slip [f]  O   freq(f+1) slip flag
*                               (bit8-7:rcv1 LLI, bit6-5:rcv2 LLI,
*                                bit2:parity unknown, bit1:slip)
*                .lock [f]  IO  freq(f+1) carrier lock count
*                .outc [f]  IO  freq(f+1) carrier outage count
*                .slipc[f]  IO  freq(f+1) cycle slip count
*                .rejc [f]  IO  freq(f+1) data reject count
*                .gf        IO  geometry-free phase (L1-L2) (m)
*                .gf2       IO  geometry-free phase (L1-L5) (m)
*            rtk->nfix      IO  number of continuous fixes of ambiguity
*            rtk->neb       IO  bytes of error message buffer
*            rtk->errbuf    IO  error message buffer
*            rtk->tstr      O   time string for debug
*            rtk->opt       I   processing options
*          obsd_t *obs      I   observation data for an epoch
*                               obs[i].rcv=1:rover,2:reference
*                               sorted by receiver and satellte
*          int    n         I   number of observation data
*          nav_t  *nav      I   navigation messages
* return : status (0:no solution,1:valid solution)
* notes  : before calling function, base station position rtk->sol.rb[] should
*          be properly set for relative mode except for moving-baseline
*-----------------------------------------------------------------------------*/
extern void ppp_rtk_pos(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav)
{
    const prcopt_t *opt=&rtk->opt;
    double *rs,*dts,*var,*v,*H,*R,*azel,*xp,*Pp,*Qp,dr[3]={0},std[3];
    char str[32];
    int i,j,nv,info,svh[MAXOBS],exc[MAXOBS]={0},vflg[MAXOBS*NFREQ*4+1],stat=SOLQ_SINGLE;

    time2str(obs[0].time,str,2);
    trace(3,"ppprtkpos   : time=%s nx=%d n=%d\n",str,rtk->nx,n);

    double tow = time2gpst(obs[0].time, NULL);

    rs=mat(6,n); dts=mat(2,n); var=mat(1,n); azel=zeros(2,n);

    for (i=0;i<MAXSAT;i++) for (j=0;j<opt->nf;j++) rtk->ssat[i].fix[j]=0;
    for (i=0;i<n&&i<MAXOBS;i++) for (j=0;j<opt->nf;j++) {
            rtk->ssat[obs[i].sat-1].snr_rover[j]=obs[i].SNR[j];
            rtk->ssat[obs[i].sat-1].snr_base[j] =0;
        }

    /* temporal update of ekf states */
    udstate_ppp(rtk,obs,n,nav);

    /* satellite positions and clocks */
    satposs(obs[0].time,obs,n,nav,rtk->opt.sateph,rs,dts,var,svh);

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
    xp=mat(rtk->nx,1); Pp=zeros(rtk->nx,rtk->nx); Qp=zeros(rtk->nx,rtk->nx);
    v=mat(nv,1); H=mat(rtk->nx,nv); R=mat(nv,nv);

    for (i=0;i<MAX_ITER;i++) {
        matcpy(xp,rtk->x,rtk->nx,1);
        matcpy(Pp,rtk->P,rtk->nx,rtk->nx);

        /* prefit residuals */
        if (!(nv=ppprtk_res(0,obs,n,rs,dts,var,svh,dr,exc,nav,xp,rtk,v,H,R,azel,vflg))) {
            trace(2,"%s ppprtk (%d) no valid obs data\n",str,i+1);
            break;
        }
        /* Kalman filter measurement update */
        matcpy(Pp,rtk->P,rtk->nx,rtk->nx);
        if ((info=filter2(rtk,xp,Pp,Qp,H,v,R,rtk->nx,nv,vflg,0))!=0) {
            trace(2,"ppp-rtk filter error %s info=%d\n",time_str(rtk->sol.time,0),info);
//            if (i==(rtk->opt.niter-1) && k==(MAXREF-1)) stat=SOLQ_NONE;
            continue;
        }
        if (ppprtk_res(i+1,obs,n,rs,dts,var,svh,dr,exc,nav,xp,rtk,v,H,R,azel,vflg)) {
            matcpy(rtk->x,xp,rtk->nx,1);
            matcpy(rtk->P,Pp,rtk->nx,rtk->nx);
            stat=SOLQ_PPPRTK;
            break;
        }
//        /* postfit residuals of float solution */
//        if (zdres(obs,n,rs,dts,var,svh,exc,nav,xp,y,e,azel,rtk)) {
//            nv = sdres(rtk,nav,xp,obs,y,e,azel,n,v,NULL,R,vflg,exc,k);
//            /* validation of float solution */
//            filter2(rtk,xp,Pp,NULL,H,v,R,rtk->nx,nv,vflg,1);
//            if (rtk->sol.chisq<100.0) break;
//        }
//        matcpy(xp,rtk->x,rtk->nx,1);
//        if (i==(rtk->opt.niter-1) && k==(MAXREF-1)) {
//            stat=SOLQ_NONE;
//            trace(2,"measurement update failed \n");
//        }
    }
}
//extern void ppp_rtk_pos(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav)
//{
//    static gtime_t regularly = {-1, 0.0};
//    prcopt_t *opt=&rtk->opt;
//    double *rs,*dts,*var,*y,*e,*v,*azel,*H,*R,*xp,*Pp,*Qp,*xa,*bias;
//    double el[MAXSAT];
//    int i,j,k=0,l,f,nv,info,nf=rtk->opt.nf,sati,exc[MAXOBS]={0};
//    int stat = (rtk->opt.mode <= PMODE_DGPS) ? SOLQ_DGPS : SOLQ_FLOAT;
//    int vflg[MAXOBS*NFREQ*4+1],svh[MAXOBS],nb,isat[MAXSAT];
//    float age;
//    static double cpc[MAXSAT*NFREQ]={0};
//    static gtime_t pt0[MAXSAT]={0};
//    double cpc_[MAXSAT*NFREQ],dist;
//    gtime_t pt0_[MAXSAT];
//    static int resetcnt=0,cntdiffp=0,np;
//    double pdop;
//    static int backup = 0;
//    double pos[3];
//    gtime_t temp;
//    int nn;
//
//    trace(2,"ppp_rtk_pos   : time=%s nx=%d n=%d \n",time_str(obs[0].time,0),rtk->nx,n);
//
//    rs=mat(6,n); dts=mat(2,n); var=mat(1,n); azel=zeros(2,n);
//    nv=n*nf*2*3;
//    y = mat(nv,1); e = zeros(n,3);
//
//    for (i=0;i<MAXSAT;i++) {
//        rtk->ssat[i].sys = satsys(i+1,NULL);
//        for (j=0;j<NFREQ;j++) rtk->ssat[i].vsat[j] = rtk->ssat[i].snr_rover[j] = 0;
//    }
//
//    for (i=0;i<MAXSAT;i++) rtk->ssat[i].fix[0]=0;
//
//    /* reset all states if time difference between current
//    and previous exceeds MAXOBSLOSS */
//    if (rtk->tt>opt->maxobsloss) {
//        for (i=0;i<rtk->nx;i++) rtk->x[i]=0.0;
//    }
//
//    regularly = (regularly.time == -1 ? obs[0].time: regularly);
//    ++resetcnt;
//
//    /* temporal update of states */
//    udstate_ppp(rtk,obs,n,nav);
//
//    /* satellite positions and clocks */
//    satposs(obs[0].time,obs,n,nav,rtk->opt.sateph,rs,dts,var,svh);
//
//    xp=mat(rtk->nx,1); Pp=zeros(rtk->nx,rtk->nx); xa = mat(rtk->nx,1);
//    Qp=zeros(rtk->nx,rtk->nx);
//
//    matcpy(xp,rtk->x,rtk->nx,1);
//
//    v=mat(nv,1);  R=mat(nv,nv); H=mat(rtk->nx,nv);
//    bias = mat(rtk->nx,1);
//
//    for (i=0;i<rtk->opt.niter;i++) {
//
//        for (k=0;k<MAXREF;k++) {
//            nv=zdres(obs,n,rs,dts,var,svh,exc,nav,xp,y,e,azel,rtk);
//            if (!nv) {
//                trace(2,"rover initial position error\n");
//                stat=SOLQ_NONE;
//                break;
//            }
//            /* single-differenced residuals and partial derivatives */
//            if ((nv=sdres(rtk,nav,xp,obs,y,e,azel,n,v,H,R,var,vflg,exc,k))<=0) {
//                trace(2,"no single-differenced residual\n");
//                stat=SOLQ_NONE;
//                break;
//            }
//            /* Kalman filter measurement update */
//            matcpy(Pp,rtk->P,rtk->nx,rtk->nx);
//            if ((info=filter2(rtk,xp,Pp,Qp,H,v,R,rtk->nx,nv,vflg,0))!=0) {
//                trace(2,"ppp-rtk filter error %s info=%d\n",time_str(rtk->sol.time,0),info);
//                if (i==(rtk->opt.niter-1) && k==(MAXREF-1)) stat=SOLQ_NONE;
//                continue;
//            }
//            /* postfit residuals of float solution */
//            if (zdres(obs,n,rs,dts,var,svh,exc,nav,xp,y,e,azel,rtk)) {
//                nv = sdres(rtk,nav,xp,obs,y,e,azel,n,v,NULL,R,var,vflg,exc,k);
//                /* validation of float solution */
//                filter2(rtk,xp,Pp,NULL,H,v,R,rtk->nx,nv,vflg,1);
//                if (rtk->sol.chisq<100.0) break;
//            }
//            matcpy(xp,rtk->x,rtk->nx,1);
//            if (i==(rtk->opt.niter-1) && k==(MAXREF-1)) {
//                stat=SOLQ_NONE;
//                trace(2,"measurement update failed \n");
//            }
//        }
//    }
//    /* update process noise of ionoshepre delay */
//    if (rtk->opt.ionoopt==IONOOPT_EST_ADPT) {
//        for (i=0;i<n;i++) {
//            j=II(obs[i].sat,&rtk->opt);
//            rtk->Q[j+j*rtk->nx]=rtk->opt.forgetion*rtk->Q[j+j*rtk->nx]+
//                                (1.0-rtk->opt.forgetion)*SQR(rtk->opt.afgainion)*Qp[j+j*rtk->nx];
//        }
//    }
//    /* update process noise of pos, vel, and acc */
//    if (rtk->opt.prnadpt) {
//        np=NP(opt);
//        for (i=0;i<np;i++) for (j=0;j<np;j++) {
//                rtk->Q[i+j*rtk->nx]=rtk->opt.forgetpva*rtk->Q[i+j*rtk->nx]+
//                                    (1.0-rtk->opt.forgetpva)*SQR(rtk->opt.afgainpva)*Qp[i+j*rtk->nx];
//        }
//    }
//    if (stat!=SOLQ_NONE) {
//        /* upate state and covariance matrix */
//        matcpy(rtk->x, xp, rtk->nx, 1);
//        matcpy(rtk->P, Pp, rtk->nx, rtk->nx);
//        /* update ambiguity control struct */
//        rtk->sol.ns = 0;
//        for (i=0;i<n;i++) {
//            sati = obs[i].sat;
//            for (f=0;f<nf;f++) {
//                if (!rtk->ssat[sati-1].vsat[f]) continue;
//                rtk->ssat[sati-1].lock[f]++;
//                rtk->ssat[sati-1].outc[f]=0;
//                if (f==0) rtk->sol.ns++; /* valid satellite count by L1 */
//            }
//        }
//        /* lack of valid satellites */
//        if (rtk->sol.ns<4) {
//            trace(2,"lack of valid satellites.\n");
//            stat=SOLQ_NONE;
//        }
//    }
//
//    /* keep symmetry of covariance matrix */
//    for (i=0;i<rtk->nx;i++) for (j=0;j<i;j++) {
//        rtk->P[i+j*rtk->nx]=rtk->P[j+i*rtk->nx]=(rtk->P[i+j*rtk->nx]+rtk->P[j+i*rtk->nx])*0.5;
//    }
//
//    /* reset all states due to large differece in solution between point pos and pprtk solutions */
//    if (rtk->opt.maxdiffp>0.0&&norm(rtk->x,3)>0.0&&norm(rtk->sol.rr,3)>0.0) {
//        dist=SQR(rtk->x[0]-rtk->sol.rr[0])+SQR(rtk->x[1]-rtk->sol.rr[1])+SQR(rtk->x[2]-rtk->sol.rr[2]);
//        if (dist>SQR(rtk->opt.maxdiffp)) {
//            ++cntdiffp;
//            if (cntdiffp>rtk->opt.poserrcnt) {
//                trace(2,"reset all states due to large pos error dist = %.2f\n",sqrt(dist));
//                stat=SOLQ_NONE;
//                for (i=0;i<3;i++) {
//                    rtk->x[i]=rtk->sol.rr[i] ;
//                    rtk->P[i+i*rtk->nx]=(double)rtk->sol.qr[i];
//                }
//                cntdiffp=0;
//            }
//        } else {
//            cntdiffp=0;
//        }
//    }
//
//    /* save solution status */
//    if (stat==SOLQ_FIX) {
//        for (i=0;i<3;i++) {
//            rtk->sol.rr[i] = rtk->xa[i];
//            rtk->sol.qr[i] = (float)rtk->Pa[i+i*rtk->na];
//        }
//        rtk->sol.qr[3] = (float)rtk->Pa[1];
//        rtk->sol.qr[4] = (float)rtk->Pa[1+2*rtk->na];
//        rtk->sol.qr[5] = (float)rtk->Pa[2];
//    } else {
//        for (i=0;i<3;i++) {
//            rtk->sol.rr[i] = rtk->x[i];
//            rtk->sol.qr[i] = (float)rtk->P[i+i*rtk->nx];
//        }
//        rtk->sol.qr[3] = (float)rtk->P[1];
//        rtk->sol.qr[4] = (float)rtk->P[1+2*rtk->nx];
//        rtk->sol.qr[5] = (float)rtk->P[2];
//        rtk->nfix = 0;
//    }
//
//    for (i=0; i<n; i++) {
//        for (j=0; j<nf; j++) {
//            if (obs[i].L[j]==0.0) continue;
//            rtk->ssat[obs[i].sat-1].pt[obs[i].rcv-1][j] = obs[i].time;
//            rtk->ssat[obs[i].sat-1].ph[obs[i].rcv-1][j] = obs[i].L[j];
//        }
//    }
//    for (i=0;i<n;i++) {
//        for (j=0;j<nf;j++) {
//            rtk->ssat[obs[i].sat-1].snr_rover[j] = obs[i].SNR[j];
//        }
//    }
//    for (i=0;i<MAXSAT;i++) {
//        for (j=0;j<nf;j++) {
//            if (rtk->ssat[i].fix[j]==2 && stat!=SOLQ_FIX) rtk->ssat[i].fix[j]=1;
//            if (rtk->ssat[i].slip[j]&1) rtk->ssat[i].slipc[j]=1;
//        }
//    }
//
//    if (stat!=SOLQ_NONE) rtk->sol.stat=stat;
//    else rtk->sol.stat=SOLQ_SINGLE;
//
//    if (stat==SOLQ_NONE) {
//        if (rtk->opt.dynamics) {
//            for (i=0;i<rtk->nx;i++) rtk->x[i]=0.0;
//        } else {
//            for (i=NP(opt);i<rtk->nx;i++) rtk->x[i]=0.0;
//        }
//    }
//
//    for (l=0;l<MAXSAT;l++) {
//        pt0[l]=pt0_[l];
//        for (f=0;f<NFREQ;f++) cpc[l*NFREQ+f]=cpc_[l*NFREQ+f];
//    }
//
//    free(rs); free(dts); free(var); free(y) ; free(e); free(azel);
//    free(xp); free(Pp); free(xa); free(v); free(H); free(R); free(bias);
//    free(Qp);
//}
//    if (opt->regularly != 0 && timediff(obs[0].time, regularly) >= (double)opt->regularly) {
//        trace(1, "ppp_rtk_pos(): regularly reset filter, tow=%.1f, network=%d\n", time2gpst(obs[0].time, NULL), grid.network);
//        for (i=0;i<rtk->nx;i++) rtk->x[i]=0.0;
//        rtk->sol.stat=SOLQ_SINGLE;
//        regularly = obs[0].time;
//        resetfilterflag(nav);
//        clear_current_cssr();
//        resetcnt=0;
//        free(rs); free(dts); free(var); free(y) ; free(e); free(azel);
//        return;
//    }
//
//    if (nav->filreset == TRUE) {
//        trace(1, "ppp_rtk_pos(): reset filter, tow=%.1f, network=%d\n", time2gpst(obs[0].time, NULL), grid.network);
//        if (rtk->opt.dynamics) {
//            for (i=0;i<rtk->nx;i++) rtk->x[i]=0.0;
//        } else {
//            for (i=NP(opt);i<rtk->nx;i++) rtk->x[i]=0.0;
//        }
//        rtk->sol.stat=SOLQ_FLOAT;
//        resetfilterflag(nav);
//        stat = SOLQ_FLOAT;
//        resetcnt=0;
//    }
//
//    if (nav->ionoreset == TRUE) {
//        trace(2, "ppp_rtk_pos(): change grid, tow=%.1f, network=%d\n", time2gpst(obs[0].time, NULL), grid.network);
//        for (i = 1; i <= MAXSAT; ++i) {
//            rtk->x[II(i,opt)] = 0.0;
//        }
//        nav->ionoreset = FALSE;
//    }