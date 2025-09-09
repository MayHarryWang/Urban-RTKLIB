//
// Created by User on 2024/4/30.
//
#include "../include/rtklib.h"

#define RTCM_MN_CSSR             4073   /* Compact SSR Message Number */

#define BCSSR_BYTELEN            1060   /* MADOCA-PPP Message 5 frames Byte Length */

#define BCSSR_ST_MASK               1   /* Compact SSR Mask */
#define BCSSR_ST_OC                 2   /* Compact SSR GNSS Orbit Correction */
#define BCSSR_ST_DCB                3   /* Compact SSR GNSS Satellite Differential Code Bias */
#define BCSSR_ST_CC                 4   /* Compact SSR GNSS Clock Correction */
#define BCSSR_ST_URA                5   /* Compact SSR GNSS URA */
#define BCSSR_ST_CC1                6   /* Compact SSR GNSS Clock + Orbit Correction - combination 1 */
#define BCSSR_ST_CC2                7   /* Compact SSR GNSS Clock + Orbit Correction - combination 2 */
#define BCSSR_ST_NULL              63   /* Compact SSR GNSS Null message */

#define BCSSR_CTYPE_MASK     0
#define BCSSR_CTYPE_OC       1
#define BCSSR_CTYPE_CC       2
#define BCSSR_CTYPE_CB       3
#define BCSSR_CTYPE_URA      4

#define BCSSR_VALID_OC             60   /* Nominal Validity Period[s] (Table 4.2.2-3) */
#define BCSSR_VALID_CC             10
#define BCSSR_VALID_CB             60
#define BCSSR_VALID_PB             60
#define BCSSR_VALID_URA            60

#define BCSSR_MAX_SYS               4   /* GNSS ID (Table 4.2.2-7) w/o SBS */
#define BCSSR_SYS_GPS               0   /* GNSS ID follows MADOCA */
#define BCSSR_SYS_GLO               1
#define BCSSR_SYS_GAL               2
#define BCSSR_SYS_BDS               3

//#define MCSSR_MAX_SATMASK          40   /* Satellite Mask (Table 4.2.2-8) */
//#define MCSSR_SATMASK_GPS_U  0xFFFFFFFFu /* Note, U and L for -Wlong-long Avoidance */
//#define MCSSR_SATMASK_GPS_L  0xFF
//#define MCSSR_SATMASK_GLO_U  0xFFFFFF00u
//#define MCSSR_SATMASK_GLO_L  0x00
//#define MCSSR_SATMASK_GAL_U  0xFFFFFFFFu
//#define MCSSR_SATMASK_GAL_L  0xF8
//#define MCSSR_SATMASK_BDS_U  0xFFFFFFFFu
//#define MCSSR_SATMASK_BDS_L  0xFF
//#define MCSSR_SATMASK_QZS_U  0xFFC00000u
//#define MCSSR_SATMASK_QZS_L  0x00

#define BCSSR_MAX_SIGMASK          16   /* Signal Mask (Table 4.2.2-9) */

#define BCSSR_INVALID_15BIT    (-16383)   /* Invalid Value (Different with MADOCA.) */
#define BCSSR_INVALID_13BIT     (-4096)
#define BCSSR_INVALID_11BIT     (-1024)

#define MCSSR_MAX_PRN_CHECK         7   /* Max track MADOCA-PPP signal for PRN auto selection */

#define INVALID_VALUE           (-10000)

/* BDS SSR mask order */
static const int sys_mask[4] = {
        BCSSR_SYS_BDS, BCSSR_SYS_GPS, BCSSR_SYS_GAL, BCSSR_SYS_GLO
};

/* SSR signal and tracking mode IDs ------------------------------------------*/
static const uint8_t bssr_sig_gps[16]={
        CODE_L1C,CODE_L1P,0,0,CODE_L1L,CODE_L1X,0,CODE_L2L,
        CODE_L2X,0,0,CODE_L5I, CODE_L5Q, CODE_L5X,0, 0};
static const uint8_t bssr_sig_cmp[16]={
        CODE_L2I,CODE_L1D, CODE_L1P,0,CODE_L5D,CODE_L5P,0,CODE_L7D,
        CODE_L7P,0,0,0,CODE_L6I,0,0,0};
static const uint8_t bssr_sig_glo[16]={
        CODE_L1C,CODE_L1P,CODE_L2C,0,0,0,0,0,
        0,0, 0, 0, 0, 0, 0, 0};
static const uint8_t bssr_sig_gal[16]={
        0,CODE_L1B,CODE_L1C, 0, CODE_L5Q,CODE_L5I,0,
        CODE_L7I,CODE_L7Q,0,0,CODE_L6C,0,0,0, 0};

typedef struct {
    gtime_t gt;                     /* current Epoch Time 1s */
    int prn;                        /* current Msg. PRN */
    int prn_chk_cnt;                /* check counter for PRN auto selection */
    int navsys;                     /* navigation system */
    uint8_t buff[BCSSR_BYTELEN];    /* Compact-SSR Message */
    int ibuff;                      /* Indicate the end of buff */
    int satlist[MAXSAT];            /* 0 : invalid, 1... : satno(G01...) */
    int gidlist[MAXSAT];            /* GNSS ID */
    int siglist[BCSSR_MAX_SYS][BCSSR_MAX_SIGMASK];/* 0:Terminate,1...:CODE_xxx */
    int nsat[BCSSR_MAX_SYS];        /* No. of sat */
    int nsig[BCSSR_MAX_SYS];        /* No. of signal */
    int ns;                         /* total No. of */
    int maxframe;                   /* set framelen[first subtype] */
    int frame;                      /* frame counter */
    int tow0;                       /* for Daily Epoch Time 1s (different with MADOCA) */
    int ep0;                        /* for Hourly Epoch Time 1s regresses check */
    int iod;                        /* IOD SSR */
    int iodc_clk[MAXSAT];           /* IODC of clock */
    int iodc_orb[MAXSAT];           /* IODC of orbit */
    int iodp, iodp_p;               /* IODP and previous IODP */
    int mask_id;                    /* Indicate GPS or Galileo */
    int mask_clkid;                 /* Clock bias correction mask */
    int iod_ssr;                    /* IOD of SSR */
    int cstat;                      /* Status of CSSR */
} bcssr_t;

bcssr_t _bcssr;

/* ---------------------------------------------------------------------------*/
static double decode_sval(unsigned char *buff, int i, int n, double lsb)
{
    int slim=-((1<<(n-1))-1)-1,v;
    v = getbits(buff, i, n);
    return (v==slim) ? INVALID_VALUE:(double)v*lsb;
}

/* ---------------------------------------------------------------------------*/
static int gnssid2sys(int gnssid)
{
    switch(gnssid){
        case BCSSR_SYS_GPS : return SYS_GPS;
        case BCSSR_SYS_GLO : return SYS_GLO;
        case BCSSR_SYS_GAL : return SYS_GAL;
        case BCSSR_SYS_BDS : return SYS_CMP;
    }
    return -1;
}



/* ---------------------------------------------------------------------------*/
static int svmask2list(uint64_t mask, int gnssid, int *satlist, int *gidlist, int len)
{
    int i,offp=1,ns=0;
    uint64_t svbit = (uint64_t)1 << (len - 1);

    for(i = 0; i < len; i++){
        if(mask & svbit) {
            satlist[ns] = satno(gnssid2sys(gnssid),offp+i);
            gidlist[ns] = gnssid;
            ns++;
        }
        svbit >>= 1;
    }
    return ns;
}

/* adjust weekly rollover of gps time ----------------------------------------*/
static void adjweek(gtime_t *gt, double tow)
{
    double tow_p;
    int week;

    /* if no time, get cpu time */
    if (gt->time == 0) *gt = utc2gpst(timeget());
    tow_p = time2bdt(*gt, &week);
    if      (tow < tow_p - 302400.0) tow+=604800.0;
    else if (tow > tow_p + 302400.0) tow-=604800.0;
    *gt = bdt2gpst(bdt2time(week, tow));
}

static int slot2prn(const int slot, int *prn_idx, int *sys) {
    int prn = 0;
    if (slot >= 1 && slot <= 63) {
        /* BDS */
        *sys = SYS_CMP;
        prn = slot;
        *prn_idx = satno(*sys, prn);
    }
    else if (slot > 63 && slot <= 100) {
        /* GPS */
        *sys = SYS_GPS;
        prn = slot - 63;
        *prn_idx = satno(*sys, prn);
    }
    else if (slot > 100 && slot <= 137) {
        /* Galileo */
        *sys = SYS_GAL;
        prn = slot - 100;
        *prn_idx = satno(*sys, prn);
    }
    else if (slot > 137 && slot <= 174) {
        /* GLONASS */
        *sys = SYS_GLO;
        prn = slot -137;
        *prn_idx = satno(*sys, prn);
    }
    return prn;
}

static double quality_idx(int ura) {
    double y = 0.0;
    if (ura<= 0) return y;
    if (ura>=63) return 5.4665;
    y = (pow(3.0,(ura>>3)&7) * (1.0 + (ura&7) / 4.0) - 1.0) * 1E-3;
    return y;
}

static void StrToHex(uint8_t *pbDest, const char *pbSrc)
{
    char h1, h2;
    unsigned char s1, s2;
    int i, length=0;
    while (pbSrc[length] != '\0') {
        length++;
    }

    for (i = 0; i < length/2; i++) {
        h1 = pbSrc[2*i];
        h2 = pbSrc[2*i+1];

        s1 = toupper(h1) - 0x30;
        if (s1 > 9) {
            s1 -= 7;
        }

        s2 = toupper(h2) - 0x30;
        if (s2 > 9) {
            s2 -= 7;
        }

        pbDest[i] = (uint8_t) (s1*16+s2);
    }
}

/* decode BDS B2b-PPP B2b CSSR header ------------------------------------------*/
static int decode_bcssr_head(bcssr_t *bc, int *iod, int *ep, int i, int st)
{
    *ep     = getbitu(bc->buff, i, 17); i += 21; /* Skip reserved flag*/
    *iod    = getbitu(bc->buff, i, 2);  i +=  2;

    return i;
}

/* decode BDS B2b-PPP B2b CSSR ST1 sv mask message --------------------------------*/
static int decode_bcssr_mask(bcssr_t *bc, int i)
{
    int iod, ep, iodp, j, gnssidx, tow0;
    uint64_t bds_mask, gps_mask, gal_mask, glo_mask, sv_mask;
    int nsat_bds, nsat_gps, nsat_gal, nsat_glo, nsat, len;
//    int bds_sat[63], gps_sat[37], gal_sat[37], glo_sat[37];

    i           = decode_bcssr_head(bc, &iod, &ep, i, BCSSR_ST_MASK);
    iodp        = getbitu(bc->buff, i, 4); i +=  4;

    bc->iodp    = iodp;
    bc->iod     = iod;
    tow0        = time2gpst(bc->gt, NULL);
    bc->tow0    = (tow0 / 86400) * 86400;
    adjweek(&bc->gt, bc->tow0+ep);

    if (bc->iodp_p != bc->iodp) {
        bc->iodp_p = bc->iodp;
    }
    bc->ns = 0;

    for (j = 0; j < BCSSR_MAX_SYS; j++) {
        bc->nsig[j] = 0;
        bc->nsat[j] = 0;
    }

    for (j = 0; j < BCSSR_MAX_SYS; j++) {
        gnssidx = sys_mask[j];
        switch (gnssidx) {
            case BCSSR_SYS_GPS: len =  5; break;
            case BCSSR_SYS_BDS: len = 31; break;
            case BCSSR_SYS_GLO: len =  5; break;
            case BCSSR_SYS_GAL: len =  5; break;
        }
        sv_mask = (uint64_t)getbitu(bc->buff, i, len)<<32;  i += len;
        sv_mask|= (uint64_t)getbitu(bc->buff, i, 32);       i += 32;
        nsat    = svmask2list(sv_mask, gnssidx,
                              &bc->satlist[bc->ns], &bc->gidlist[bc->ns], 32+len);
        bc->ns  += nsat;
        bc->nsat[gnssidx] = nsat;
    }
    bc->cstat |= (1 << BCSSR_CTYPE_MASK);
    return i;
}

/* decode BDS B2b-PPP B2b CSSR ST2 orbit message --------------------------------*/
static int decode_bcssr_oc(bcssr_t *bc, ssr_t *ssr, int i)
{
    int j, k, iod, ep, iodp, st1, tow0;
    int slot, iodn, iodc, ura, prn, prn_idx, sys;
    double dx,dy,dz;
    char satid[8];
    double ura_idx;
    i = decode_bcssr_head(bc, &iod, &ep, i, BCSSR_ST_OC);

    tow0        = time2gpst(bc->gt, NULL);
    bc->tow0    = (tow0 / 86400) * 86400;
    adjweek(&bc->gt, bc->tow0+ep);

    if (_bcssr.iod != iod) {
        return 0;
    }

    for (j = 0; j < 6; j++) {
        slot        = getbitu(bc->buff, i, 9); i += 9;
        prn         = slot2prn(slot, &prn_idx, &sys);
        if (prn == 0) continue;

        iodn        = getbitu(bc->buff, i, 10); i +=10; /* IOD of navigation message */
        iodc        = getbitu(bc->buff, i,  3); i += 3; /* IOD of correction */
        dx          = decode_sval(bc->buff, i, 15, 0.0016); i +=15;
        dy          = decode_sval(bc->buff, i, 13, 0.0064); i +=13;
        dz          = decode_sval(bc->buff, i, 13, 0.0064); i +=13;
        ura         = getbitu(bc->buff, i,  6); i += 6;

        if ((dx == INVALID_VALUE) ||
            (dy == INVALID_VALUE) ||
            (dz == INVALID_VALUE)) continue;

        iodn        = iodn & (0xff);    /* IODC -> IODE */
        ura_idx     = quality_idx(ura); /* For value check */
        bc->iodc_orb[prn_idx-1] = iodc;

        /* Assign deph and ura to ssr struct, not done yet */
        if (sys&bc->navsys) {
            ssr[prn_idx-1].t0[0]   = bc->gt;
            ssr[prn_idx-1].udi[0]  = 96.0;
            ssr[prn_idx-1].iod[0]  = iod;
            ssr[prn_idx-1].iode    = iodn;
            ssr[prn_idx-1].deph[0] = dx;
            ssr[prn_idx-1].deph[1] = dy;
            ssr[prn_idx-1].deph[2] = dz;

            ssr[prn_idx-1].ura     = ura;
            ssr[prn_idx-1].udi[3]  = 96.0;
            ssr[prn_idx-1].iod[3]  = iod;

            for(k = 0; k < 3; k++) ssr[prn_idx-1].ddeph[k] = 0.0;
            ssr[prn_idx-1].update=1;
        }
    }
    bc->cstat |= (1 << BCSSR_CTYPE_OC);
    return i;
}

/* decode BDS B2b-PPP B2b CSSR ST3 DCB message --------------------------------*/
static int decode_bcssr_dcb(bcssr_t *bc, ssr_t *ssr, int i)
{
    int j, k, m, iod, ep, iodp, st1, tow0, iodc, dclk, sys;
    char satid[8];
    i = decode_bcssr_head(bc, &iod, &ep, i, BCSSR_ST_CC);

    tow0        = time2gpst(bc->gt, NULL);
    bc->tow0    = (tow0 / 86400) * 86400;
    adjweek(&bc->gt, bc->tow0+ep);

    if (_bcssr.iod != iod) {
        return 0;
    }

    int n_sat, slot, n_sig, prn, prn_idx, sig_idx;
    double cb;
    double cbias[MAXCODE];
    n_sat       = getbitu(bc->buff, i, 5);  i +=  5;

    for (j = 0; j < n_sat; j++) {
        slot        = getbitu(bc->buff, i, 9);  i += 9;
        prn         = slot2prn(slot, &prn_idx, &sys);
//        sys         = satsys(prn_idx, NULL);
        if (prn == 0) continue;
        n_sig       = getbitu(bc->buff, i, 4);  i += 4;
        for (k = 0; k < n_sig; k++) {
            sig_idx = getbitu(bc->buff, i, 4);  i += 4;
            cb      = decode_sval(bc->buff, i, 12, 0.017);      i += 12;

            if (cb == INVALID_VALUE) continue;

            switch (sys) {
                case SYS_GPS: cbias[bssr_sig_gps[sig_idx]-1] = -cb;
                case SYS_CMP: cbias[bssr_sig_cmp[sig_idx]-1] = -cb;
                case SYS_GAL: cbias[bssr_sig_gal[sig_idx]-1] = -cb;
                case SYS_GLO: cbias[bssr_sig_glo[sig_idx]-1] = -cb;
                default: cb = 0.0;
            }
        }
        /* Assign differential code bias to ssr struct, not done yet */
        if (sys&bc->navsys) {
            ssr[prn_idx-1].t0[4]   = bc->gt;
            ssr[prn_idx-1].udi[4]  = 86400.0;
            ssr[prn_idx-1].iod[4]  = iod;
            for (m=0;m<MAXCODE;m++) ssr[prn_idx-1].cbias[m]=(float)cbias[m];
            ssr[prn_idx-1].update=1;
        }
    }
    bc->cstat |= (1 << BCSSR_CTYPE_CB);
    return i;
}

/* decode BDS B2b-PPP B2b CSSR ST4 clock message --------------------------------*/
static int decode_bcssr_cc(bcssr_t *bc, ssr_t *ssr, int i)
{
    int j, iod, ep, iodp, st1, tow0, iodc, dclk;
    char satid[8];
    i = decode_bcssr_head(bc, &iod, &ep, i, BCSSR_ST_CC);

    tow0        = time2gpst(bc->gt, NULL);
    bc->tow0    = (tow0 / 86400) * 86400;
    adjweek(&bc->gt, bc->tow0+ep);

    iodp        = getbitu(bc->buff, i, 4);  i +=  4;
    st1         = getbitu(bc->buff, i, 5);  i +=  5;

    if ((_bcssr.iod != iod) || (bc->iodp != iodp)) {
        return 0;
    }

    int sat, sys;
    for (j = 0; j < 23; j++) {
        iodc    = getbitu(bc->buff, i, 3);  i +=  3;
        dclk    = getbits(bc->buff, i, 15); i += 15;

        sat     = bc->satlist[st1*23 + j];
        satno2id(sat, satid);
        sys     = satsys(sat, NULL);

        if (sat == 0) continue;
        if (dclk == BCSSR_INVALID_15BIT) continue; /* invalid value */

        bc->iodc_clk[sat-1] = iodc;
        trace(4,"decode_bcssr_cc :%s,i=%4d,j=%3d,sat=%s,dclk=%6d,%8.4f\n",
              time_str(_bcssr.gt,3),i,j,satid,dclk,dclk*0.0016);

        /* Assign dclk to ssr struct, not done yet */
        if (sys&bc->navsys) {
            ssr[sat-1].t0[1]   = bc->gt;
            ssr[sat-1].udi[1]  = 12.0;
            ssr[sat-1].iod[1]  = iod;
            ssr[sat-1].dclk[0] = dclk * (-0.0016);
            ssr[sat-1].dclk[1] = 0.0;
            ssr[sat-1].dclk[2] = 0.0;
            ssr[sat-1].update=1;
        }
    }
    bc->cstat |= (1 << BCSSR_CTYPE_CC);
    return i;
}

/* decode BDS B2b message ----------------------------------------------------
* decode Beidou B2b message and convert to RTCM SSR
* args   : rtcm_t *rtcm IO   rtcm control struct
* return : status (-1: error message, 0: no message, 10: input ssr messages)
* note   : before calling the function, init_bcssr()
*-----------------------------------------------------------------------------*/
extern int decode_bds_b2msg(rtcm_t *rtcm) {
    int i=0, j, ret=10;
    uint32_t prn=59, mt;
    mt  = getbitu(_bcssr.buff, i, 6);    i +=  6;

    trace(3,"decode_bds_b2msg : %s,prn=%d,message id=%d\n",
          time_str(_bcssr.gt,3),prn,mt);

    switch (mt) {
        case BCSSR_ST_MASK :
            i = decode_bcssr_mask(&_bcssr, i);
            break;
        case BCSSR_ST_OC :
            i = decode_bcssr_oc  (&_bcssr, rtcm->ssr, i);
            break;
        case BCSSR_ST_DCB :
            i = decode_bcssr_dcb (&_bcssr, rtcm->ssr, i);
            break;
        case BCSSR_ST_CC :
            i = decode_bcssr_cc  (&_bcssr, rtcm->ssr, i);
            break;
        case BCSSR_ST_URA :
            break;
        case BCSSR_ST_CC1 :
            break;
        case BCSSR_ST_CC2 :
            break;
        case BCSSR_ST_NULL :
            break;
        default :
            ret = -1;
    }
    if ((_bcssr.cstat & 0xf) == 0xf) {
        rtcm->bds_time = _bcssr.gt;
    }
    if (i < 0) {
        trace(2,"decode_bds_b2msg : decode error st=%d\n",mt);
        ret = -1;
    }
    return ret;
}


/* input BDS B2b message from file -------------------------------------------
* fetch next Beidou B2b message and input a messsage from file
* args   : rtcm_t *rtcm IO   rtcm control struct
*          FILE  *fp    I    file pointer
* return : status (-2: end of file, -1: error message, 0: no message,
*                  10: input CSSR messages)
* note   : before calling the function, init_bcssr()
*-----------------------------------------------------------------------------*/
extern int input_bdsb2(rtcm_t *rtcm, uint8_t data)
{
    trace(5,"input_qzssl6: data=%02x\n",data);

    return decode_bds_b2msg(rtcm);
}


/* input BDS B2b message from file -------------------------------------------
* fetch next Beidou B2b message and input a messsage from file
* args   : rtcm_t *rtcm IO   rtcm control struct
*          FILE  *fp    I    file pointer
* return : status (-2: end of file, -1...10: same as input_bdsb2())
* note   : same as input_bdsb2()
*-----------------------------------------------------------------------------*/
extern int input_bdsb2f(rtcm_t *rtcm, FILE *fp)
{
    int i,data=0,ret;

    char buff[1024], sys;
    int week, ssr_time, ssr_timep, prn, rev[2];

    trace(4,"input_bdsb2f\n");

    for(i=0;i<4096;i++) {
        char navstr[1024];
        if (!fgets(buff, sizeof(buff),fp) ||
        sscanf(buff, "%d %d %c%d %d %d %s", &week, &ssr_time,
               &sys, &prn, &rev[0], &rev[1], navstr) < 7) {
            return -2;
        }
        /* Default select C59, should be replaced (automatically switch?) */
        if (sys != 'C' || prn!=59) continue;

        StrToHex(_bcssr.buff, navstr);
//        str_hex(navstr, rtcm->buff);
        ret = input_bdsb2(rtcm,(uint8_t)data);

        if (ret) return ret;
    }
}

extern int init_bcssr(gtime_t gt, rtcm_t *rtcm)
{
    char *p, nav_buff[100];
    int bds_flg = 0;
    _bcssr.gt    = gt; /* for week number determination */
    _bcssr.prn   = -1; /* invalid value */
    _bcssr.tow0  = -1; /* invalid value */
    _bcssr.frame =  0; /* initial value */
    _bcssr.iod   = -1; /* initial value */
    _bcssr.navsys=  0;
    _bcssr.cstat =  0;
    for (int i=0; i<MAXSAT; i++) {
        _bcssr.iodc_clk[i] = -1;
        _bcssr.iodc_orb[i] = -1;
    }
    strcpy(nav_buff, rtcm->opt);
    for (p=strtok(nav_buff," ");p;p=strtok(NULL," ")) {
        if (strstr(p, "-b2b")) {
            _bcssr.navsys = atoi(strtok(NULL," "));
            bds_flg = 1;
            break;
        }
        else
            continue;
    }
    return bds_flg;
}
/* BDS-B2b-PPP correction consistency check  ---------------------------------
* check if B2b-PPP iodc of orb and clk is the same
* args   : int sat  I    sat no.
* return : B2b-PPP  true (1) or false (0)
* note   : the iodc of orb and clk should be the same
*-----------------------------------------------------------------------------*/
extern int bcssr_sel_iodc(int sat)
{
    int sys, ret=1;
    sys = satsys(sat, NULL);
    if (sys&_bcssr.navsys) {
        if ((_bcssr.iodc_clk[sat-1]==_bcssr.iodc_orb[sat-1]) &&
            (_bcssr.iodc_orb[sat-1] != -1))
            /* same iodc */
            ret=1;
        else {
            /* different iodc */
            trace(2,"bds iodc inconsistent ssr correction: %s sat=%2d orb_iod=%d orb_clk=%d\n",
                  time_str(_bcssr.gt,0),sat,_bcssr.iodc_orb[sat-1],_bcssr.iodc_clk[sat-1]);
            ret=0;
        }
    }
    return ret;
}
/* BDS-B2b-PPP bias code selection  -------------------------------------------
* select B2b-PPP code bias, phase bias code from observation code
* args   : int sys  I    navigation system
*          int code I    observation code
* return : B2b-PPP CB,PB code
* note   : ref [1] section 5.5.3.1 Applicable Signals of Code/Phase Bias
*-----------------------------------------------------------------------------*/
extern int bcssr_sel_biascode(int sys, int code)
{
    if (sys&_bcssr.navsys) {
        switch (sys) {
            case SYS_GPS:
                switch (code) {
                    case CODE_L1C: return CODE_L1C; /* L1C/A */
                    case CODE_L1P: return CODE_L1P; /* L1P */
                    case CODE_L1L: return CODE_L1L; /* L1C(P) */
                    case CODE_L1X: return CODE_L1X; /* L1C(D+P) */
                    case CODE_L2W:                  /* L2 Z-tracking, not sure if L2W applicable */
                    case CODE_L2L: return CODE_L2L; /* L2C(L) */
                    case CODE_L2X: return CODE_L2X; /* L2C(M+L) */
                    case CODE_L5I: return CODE_L5I; /* L5I */
                    case CODE_L5Q: return CODE_L5Q; /* L5Q */
                    case CODE_L5X: return CODE_L5X; /* L5X */
                }
                break;
            case SYS_CMP:
                switch (code) {
                    case CODE_L2I: return CODE_L2I; /* B1I */
                    case CODE_L1P: return CODE_L1P; /* B1C-P */
                    case CODE_L1D: return CODE_L1D; /* B1C-D */
                    case CODE_L5P: return CODE_L5P; /* B2a-P */
                    case CODE_L5D: return CODE_L5D; /* B2a-D */
                    case CODE_L7P: return CODE_L7P; /* B2b-P */
                    case CODE_L7D: return CODE_L7D; /* B2b-D */
                    case CODE_L6I: return CODE_L6I; /* B3I */
                }
                break;
        }
    }
    return CODE_NONE;
}
/* BeiDou satellite system selection  -----------------------------------------
* select MADOCA, B2b or HAS
* args   : int sys  I    navigation system
* return : -1: None 0:MADOCA-PPP 1:HAS-PPP 2:B2b-PPP
*-----------------------------------------------------------------------------*/
extern int sys_sel_bds(int sys)
{
    if (sys&_bcssr.navsys) {
        return 2;
    }
    else {
        return -1;
    }
}
/* BeiDou satellite system modification  --------------------------------------
* change navsys, discard GPS
* args   : none
* return : -1: None 0:MADOCA-PPP 1:HAS-PPP 2:B2b-PPP
*-----------------------------------------------------------------------------*/
extern void bcssr_sys_mod()
{
    _bcssr.navsys -= 1;
}