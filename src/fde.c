//
// Created by User on 2025/1/23.
//
#include "../include/rtklib.h"

#define SQR(x)      ((x)*(x))
#define SQRT(x)     ((x)<=0.0||(x)!=(x)?0.0:sqrt(x))

#define NP(opt)     ((opt)->dynamics?9:(opt)->doppler_vel?6:3)      /* Doppler aiding state number */

static double median(double *v, const int n)
{
    int i,j;
    double t,med;
    /* sorting */
    for (i=1;i<=n-1;i++) {
        for (j=1;j<=n-i;j++) {
            if (v[j]<=v[j+1]) {
                t=v[j];
                v[j]=v[j+1];
                v[j+1] = t;
            }
            else continue ;
        }
    }
    if (n%2==0) {
        med=(v[n/2]+v[n/2+1])/2.0;
    }
    else {
        med=v[n/2+1];
    }
    return med;
}
/* find median value of vector ------------------------------------------------
* args   : double   *vec       I   vector
*          int         n       I   size of vector
* return : status (1:ok,0:file open error)
*-----------------------------------------------------------------------------*/
extern void get_median(const prcopt_t *opt, double *v)
{
    double v_[NSYS][MAXOBS]={0.0},Vv[MAXOBS],med;
    int sys,nv_sys[NSYS]={0},i,j,m;

    for (m=0;m<4;m++) { /* m=0:gps/qzs/sbs,1:glo,2:gal,3:bds */
        for (i=0;i<MAXSAT;i++) {
            sys=satsys(i+1,NULL);
            if (!test_sys(sys,m,opt->qzsmodear)) continue;
            for (j=0;j<opt->nf;j++) {
                if (v[MAXSAT*j+i]==0.0) continue;
                if (nv_sys[m]>MAXOBS) continue;
                v_[m][nv_sys[m]++]=v[MAXSAT*j+i];
            }
        }
        if (!nv_sys[m]) continue;
        matcpy(Vv,v_[m],nv_sys[m],1);
        med=median(Vv,nv_sys[m]);
        for (i=0;i<MAXSAT;i++) {
            sys=satsys(i+1,NULL);
            if (!test_sys(sys,m,opt->qzsmodear)) continue;
            for (j=0;j<opt->nf;j++) {
                if (v[MAXSAT*j+i]==0.0) continue;
                v[MAXSAT*j+i]-=med; /* system median */
            }
        }
    }
}
static int subset_test(rtk_t *rtk, const double *v, const double *R, const int m, const int *ix, const int *vflg)
{
    const prcopt_t *opt=&rtk->opt;
    int i,j,k,sat,freq,exc_ix=-1,chi_flag=0,exc_flag=0;
    double vv,min_vv=100000.0,sub_vv=100000.0;

    for (i=0;i<m;i++) {
        vv=0.0;
        for (j=k=0;j<m;j++) {
            if (j==i) continue;
            vv+=v[j]*v[j]/R[j+j*m];
            k++;
        }
        if (vv<min_vv) {
            min_vv=vv;
            exc_ix=ix[i];
        }
        if (k>NP(opt)) {
            if (vv<chisqr[k-NP(opt)-1]&&vv<sub_vv) {
                min_vv=vv;
                exc_ix=ix[i];
                chi_flag = 1;
            }
        }
    }
    if (exc_ix!=-1) {
        sat =(vflg[exc_ix]>>8) & 0xFF;
        freq=(vflg[exc_ix])    & 0xF ;   /* freq=0,1,2 */
        if (opt->excopt) {
            for (i=0;i<opt->nf;i++) {
                rtk->ssat[sat-1].fsat[i]=0;
            }
        }
        else {
            rtk->ssat[sat-1].fsat[freq]=0;
        }
        exc_flag=1;
        trace(2,"subset exclusion: subset flg=%d exclude sat=%d freq=%d cnt=%d np=%d min vv=%5.3f chi-square=%5.3f\n",
              chi_flag,sat,freq+1,k,NP(opt),min_vv,chisqr[k-NP(opt)-1]);
    }
    return exc_flag;
}
static void residual_test(const int post, rtk_t *rtk, const double *v, const double *H, const double *P,
                          const double *R, const int n, const int m, const int meas, const int *vflg)
{
    const prcopt_t *opt=&rtk->opt;
    /* n:nx, m:nv */
    int i,j,k,sat,type,freq,cnt=0,*ix;
    double sig0=0.0,vv=0.0;
    char *stype;
    double *v_,*v_p,*R_,*H_,*Q_,*F_,*Qv_,*Q,*RQ,*Qvv,*inno=rtk->opt.chi_inno;
    v_=mat(m,1);  ix=imat(m,1);
    for (i=k=0;i<m;i++) {           /* residual */
        type=(vflg[i]>>4) & 0xF;    /* Phase=0, Code=1, Doppler=2, Trop=3, Iono=4 */
        if (type==MEAS_CODE||type==MEAS_PHAS||type==MEAS_DOPP) cnt++;
        if (type!=meas) continue;
        ix[k]=i;
        v_[k]=v[i];
        k++;
    }
    R_=zeros(k,k); H_=mat(n,k); Q_=mat(k,k); F_=mat(n,k); Q=mat(k,k);
    Qv_=mat(k,1); RQ=mat(k,k); Qvv=mat(k,k); v_p=mat(k,1);

    for (i=0;i<k;i++) R_[i+i*k]=R[ix[i]+ix[i]*m];
    for (i=0;i<n;i++) {
        for (j=0;j<k;j++) H_[i+j*n]=H[i+ix[j]*n];
    }
    matcpy(Q_,R_,k,k);
    matmul("NN",n,k,n,1.0,P,H_,0.0,F_);       /* Q=H'*P*H+R */
    matmul("TN",k,k,n,1.0,H_,F_,1.0,Q_);
    matcpy(Q,Q_,k,k);
    if (!matinv(Q_,k)) {
        matmul("TN",k,k,k,1.0,R_,Q_,0.0,RQ);
        matmul("NN",k,k,k,1.0,RQ,R_,0.0,Qvv);       /* posterior covariance */
        matmul("NN",k,1,k,-1.0,RQ,v_,0.0,v_p);      /* posterior residual */

        matmul("NT",k,1,k,1.0,Q_,v_,0.0,Qv_);
        matmul("NN",1,1,k,1.0,v_,Qv_,0.0,&sig0);    /* normalized innovation squared */
    }
    else return;

    for (i=0;i<k;i++) {
        sat =(vflg[ix[i]]>>8) & 0xFF;
        type=(vflg[ix[i]]>>4) & 0xF;    /* Phase=0, Code=1, Doppler=2, Trop=3, Iono=4 */
        freq=(vflg[ix[i]])    & 0xF;    /* freq=0,1,2 */
        switch (type) {
            case MEAS_PHAS: stype="L"; break;
            case MEAS_CODE: stype="P"; break;
            case MEAS_DOPP: stype="D"; break;
            default: continue;
        }
        /* normalization innovation squared check */
        if (!post&&inno[0]>0&&v_p[i]*v_p[i]>Qvv[i+i*k]*inno[0]*inno[0]) {
            /* exclude all freq */
            if (opt->excopt) {
                for (j=0;j<opt->nf;j++) {
                    rtk->ssat[sat-1].fsat[j]=0;
                }
            }
            else {
                rtk->ssat[sat-1].fsat[freq]=0;
            }
            trace(3,"outlier detection: sat=%2d %s%d res=%9.4f sig=%9.4f \n",sat,stype,freq+1,v_p[i],sqrt(R_[i+i*k]));
        }
        else if (post) {
            vv+=v_[i]*v_[i]/R_[i+i*k];
        }
    }
    if (!post||!opt->wsseopt) goto exit;

    /* posterior chi-square validation (WSSE) */
    rtk->wsse_flg=0;
    if (k>NP(opt)) {
        if (vv>chisqr[k-NP(opt)-1]) {
            /* select subset with minimum vv or until passing chi-square */
            if (subset_test(rtk,v_,R_,k,ix,vflg)) rtk->wsse_flg=1;

            trace(2,"Solution chi-square validation failed (cnt=%d np=%d vv=%.2f chi-square=%5.3f)\n",
                  k,NP(opt),vv,chisqr[k-NP(opt)-1]);
        }
        rtk->sol.chisq=vv/chisqr[k-NP(opt)-1];
    }
    else {
        if (((double)k/cnt)<0.5) {
            rtk->sol.chisq=0.0;
        }
        else {
            rtk->sol.chisq+=DIVERGE_CHI;
        }
        trace(2,"Insufficient posterior check (ratio=%.2f chi-square=%5.3f)\n",((double)k/cnt),rtk->sol.chisq);
    }
    exit:
    free(v_); free(R_); free(ix); free(H_); free(Q);
    free(F_); free(Q_); free(Qv_); free(RQ); free(v_p);
}
static void assign_t_fact(rtk_t *rtk, const double *v, const double *H, const double *P,
                         double *R, const int n, const int m, const int meas, const int *vflg)
{
    /* n:nx, m:nv */
    int i,j,k,sat,type,freq,dof,*ix;
    double sig0=0.0,t_v,mean_v=0.0,sig_v=0.0,t0,t1,fact;
    char *stype;
    double *v_,*v_p,*R_,*H_,*Q_,*F_,*Qv_,*RQ,*Qvv;
    v_=mat(m,1);  ix=imat(m,1);
    for (i=k=0;i<m;i++) {   /* residual */
        type=(vflg[i]>>4) & 0xF;    /* Phase=0, Code=1, Doppler=2, Trop=3, Iono=4 */
        if (type!=meas) continue;
        ix[k]=i;
        v_[k]=v[i];
        k++;
    }
    if (k<2) return;
    R_=zeros(k,k); H_=mat(n,k); Q_=mat(k,k); F_=mat(n,k);
    Qv_=mat(k,1); RQ=mat(k,k); Qvv=mat(k,k); v_p=mat(k,1);
    dof=k-1; t0=tdist_05[dof]; t1=tdist_01[dof];

    for (i=0;i<k;i++) R_[i+i*k]=R[ix[i]+ix[i]*m];
    for (i=0;i<n;i++) {
        for (j=0;j<k;j++) H_[i+j*n]=H[i+ix[j]*n];
    }
    matcpy(Q_,R_,k,k);
    matmul("NN",n,k,n,1.0,P,H_,0.0,F_);       /* Q=H'*P*H+R */
    matmul("TN",k,k,n,1.0,H_,F_,1.0,Q_);
    /* calculate sigma */
    rtk->sigma[meas]=0.0;
    if (!matinv(Q_,k)) {
        matmul("TN",k,k,k,1.0,R_,Q_,0.0,RQ);
        matmul("NN",k,k,k,1.0,RQ,R_,0.0,Qvv);       /* posterior covariance */
        matmul("NN",k,1,k,-1.0,RQ,v_,0.0,v_p);      /* posterior residual */

        matmul("NT",k,1,k,1.0,Q_,v_,0.0,Qv_);
        matmul("NN",1,1,k,1.0,v_,Qv_,0.0,&sig0);    /* unit weight covariance (NIS/nv) */
        rtk->sigma[meas]=sqrt(sig0/k);
    }
    else return;
    /* calculate standardized residual */
    for (i=0;i<k;i++) {
        v_p[i]=fabs(v_p[i])/(rtk->sigma[meas]*SQRT(Qvv[i+i*k]));
        mean_v+=v_p[i];
    }
    mean_v/=dof;
    for (i=0;i<k;i++) {
        sig_v+=SQR(v_p[i]-mean_v);
    }
    sig_v = SQRT(sig_v/(dof-1));
    /* calculate t-statistic residual */
    for (i=0;i<k;i++) {
        sat =(vflg[ix[i]]>>8) & 0xFF;
        type=(vflg[ix[i]]>>4) & 0xF;    /* Phase=0, Code=1, Doppler=2, Trop=3, Iono=4 */
        freq=(vflg[ix[i]])    & 0xF;    /* freq=0,1,2 */
        switch (type) {
            case MEAS_PHAS: stype="L"; break;
            case MEAS_CODE: stype="P"; break;
            case MEAS_DOPP: stype="D"; break;
            default: continue;
        }
        t_v = fabs(v_p[i]-mean_v)/sig_v;
        if (t_v>t1) {
            fact=100000.0;
        }
        else if (t_v<t0) {
            fact=1.0;
        }
        else {
            fact=(t_v/t0);
            fact*=SQR((t1-t0)/(t1-t_v));
        }
        R[ix[i]+ix[i]*m]*=fact;
        trace(3,"assign_t_fact: sat=%2d %s%d t_v=%9.4f sigma=%9.4f fact=%9.4f\n",sat,stype,freq+1,t_v,rtk->sigma[meas],fact);
    }
    free(v_); free(R_); free(ix); free(H_); free(Qvv);
    free(F_); free(Q_); free(Qv_); free(RQ); free(v_p);
}
static void assign_fact(rtk_t *rtk, const double *v, const double *Qvv, const int nv, const int *vflg,
                        double *R)
{
    int i,sat,type,freq;
    double sig0=rtk->sigma0,var,v_,std_v,C0=1.0,C1=5.0,k_huber=1.345,k_dcs=1.0,fact=1.0;
    char *stype;
    if (sig0<=0.0) return;
    for (i=0;i<nv;i++) {
        sat =(vflg[i]>>8) & 0xFF;
        type=(vflg[i]>>4) & 0xF;    /* Phase=0, Code=1, Doppler=2, TDCP=3, Trop=4, Iono=5 */
        freq=(vflg[i])    & 0xF;    /* freq=0,1,2 */
        v_=v[i]; var=Qvv[i+i*nv];
        switch (type) {
            case MEAS_PHAS: rtk->ssat[sat-1].resc[freq][2]=v_; stype="L"; break;
            case MEAS_CODE: rtk->ssat[sat-1].resp[freq][2]=v_; stype="P"; break;
            case MEAS_DOPP: rtk->ssat[sat-1].resd[0][2]   =v_; stype="D"; break;
            default: continue;
        }
        std_v=fabs(v_/sqrt(var));
        if (rtk->opt.akfopt==AKFOPT_IGG) {
            if (std_v>C1) {
                fact=100000.0;
            }
            else if (std_v<C0) {
                fact=1.0;
            }
            else {
                fact=std_v/C0;
                fact*=SQR((C1-C0)/(C1-std_v));
            }
        }
        else if (rtk->opt.akfopt==AKFOPT_HUBER) {
            if (std_v<k_huber) {
                fact=1.0;
            }
            else {
                fact=std_v/k_huber;
            }
        }
        else if (rtk->opt.akfopt==AKFOPT_DCS) {
            if (std_v * std_v > k_dcs) {
                fact=(k_dcs+std_v*std_v)/2.0*k_dcs;
                fact=SQR(fact);
            }
            else {
                fact=1.0;
            }
        }
        R[i+i*nv]*=fact;
        switch (type) {
            case MEAS_PHAS: rtk->ssat[sat-1].factc[freq]=fact;
                            rtk->ssat[sat-1].c_std[freq]=sqrt(var); break;
            case MEAS_CODE: rtk->ssat[sat-1].factp[freq]=fact;
                            rtk->ssat[sat-1].p_std[freq]=sqrt(var); break;
        }
        trace(3,"assign_fact: sat=%2d %s%d std_v=%9.4f sigma=%9.4f fact=%9.4f\n",sat,stype,freq+1,std_v,sig0,fact);
    }
}
static void adpt_meas(rtk_t *rtk, const double *v, const double *H, const double *P,
                       double *R, const int n, const int m, const int *vflg)
{
    double *RQ=mat(m,m),*Qv=mat(m,1),*v_=mat(m,1),*Qvv=mat(m,m),*F=mat(n,m),*Q=mat(m,m);
    double sigma0=0.0;
    matcpy(Q,R,m,m);
    matmul("NN",n,m,n,1.0,P,H,0.0,F);       /* Q=H'*P*H+R */
    matmul("TN",m,m,n,1.0,H,F,1.0,Q);
    if (!matinv(Q,m)) {
        rtk->sigma0=0.0;
        matmul("TN",m,m,m,1.0,R,Q,0.0,RQ);
        matmul("NN",m,m,m,1.0,RQ,R,0.0,Qvv);        /* posterior covariance */
        matmul("NN",m,1,m,-1.0,RQ,v,0.0,v_);        /* posterior residual */

        matmul("NT",m,1,m,1.0,Q,v,0.0,Qv);
        matmul("NN",1,1,m,1.0,v,Qv,0.0,&sigma0);    /* unit weight covariance (NIS/nv) */
        rtk->sigma0=sqrt(sigma0/m);
        assign_fact(rtk,v_,Qvv,m,vflg,R);
    }
    free(F); free(Q); free(RQ); free(Qv); free(v_); free(Qvv);
}
/* assign adaptive measurement factor ----------------------------------------
* args   : rtk_t  *rtk      I   rtk struct
*          double *v        I   measurement innovations
*          double *H        I   geometry matrix
*          double *P        I   state covariance
*          double *var      I/O  measurement covariance
*          double nx        I   number of state
*          double nv        I   number of measurement
*          int    *vflg     I   measurement index
* return : none
*-----------------------------------------------------------------------------*/
extern void fde_meas(const int post, rtk_t *rtk, const double *v, const double *H, const double *x,
                    const double *P, double *var, const int nx, const int nv, const int *vflg)
{
    const prcopt_t *opt=&rtk->opt;
    double *P_,*H_,*R;
    int i,j,k,*ix;
    ix=imat(nx,1); for (i=k=0;i<nx;i++) if (x[i]!=0.0&&P[i+i*nx]>0.0) ix[k++]=i;

    P_=mat(k,k); H_=mat(k,nv); R=zeros(nv,nv);
    for (i=0;i<nv;i++) for (j=0;j<nv;j++) {
        R[i+j*nv]=i==j?var[i]:0.0;
    }
    for (i=0;i<k;i++) {
        for (j=0;j<k;j++) P_[i+j*k]=P[ix[i]+ix[j]*nx];
        for (j=0;j<nv;j++) H_[i+j*k]=H[ix[i]+j*nx];
    }

    if (opt->fdeopt==FDEOPT_CODE_NIS) {
        residual_test(post,rtk,v,H_,P_,R,k,nv,MEAS_CODE,vflg);
    }
    else if (opt->fdeopt==FDEOPT_PHAS_NIS) {
        residual_test(post,rtk,v,H_,P_,R,k,nv,MEAS_PHAS,vflg);
    }
    else if (opt->fdeopt==FDEOPT_MEAS_NIS) {
        residual_test(post,rtk,v,H_,P_,R,k,nv,MEAS_CODE,vflg);
        residual_test(post,rtk,v,H_,P_,R,k,nv,MEAS_PHAS,vflg);
    }

    if (opt->akfopt==AKFOPT_HUBER||opt->akfopt==AKFOPT_IGG||opt->akfopt==AKFOPT_DCS) {
        adpt_meas(rtk,v,H_,P_,R,k,nv,vflg);
    }
    else if (opt->akfopt==AKFOPT_T_IGG) {
        for (i=0;i<3;i++) {
            if (rtk->nb[i]) {
                assign_t_fact(rtk,v,H_,P_,R,k,nv,i,vflg);
            }
        }
    }
    for (i=0;i<nv;i++) {
        var[i]=R[i+i*nv];
    }

    free(ix); free(P_); free(H_); free(R);
}