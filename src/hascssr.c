//
// Created by User on 2024/4/18.
//
#include "../include/rtklib.h"
#include "../include/gflib.h"

#define PAGECNT             53
#define MAXMS               40
#define MAXLEN              13515   /* 255*53 */
#define HCSSR_BYTELEN       1060    /* HAS Message 5 frames Byte Length */

#define HCSSR_TYPE_MASK      1   /* Mask id */
#define HCSSR_TYPE_OC        2   /* Orbit */
#define HCSSR_TYPE_CC        3   /* Clock correction */
#define HCSSR_TYPE_CB        4   /* Code bias */
#define HCSSR_TYPE_PB        5   /* Phase bias */
#define HCSSR_TYPE_SIGMASK   6   /* Signal mask */

#define HCSSR_CTYPE_MASK     0
#define HCSSR_CTYPE_OC       1
#define HCSSR_CTYPE_CC       2
#define HCSSR_CTYPE_CB       3
#define HCSSR_CTYPE_PB       4

#define HCSSR_MAX_SYS               5   /* GNSS ID (Table 4.2.2-7) w/o SBS */
#define HCSSR_SYS_GPS               0
#define HCSSR_SYS_GLO               1
#define HCSSR_SYS_GAL               2
#define HCSSR_SYS_BDS               3
#define HCSSR_SYS_QZS               4

#define HCSSR_MAX_SIGMASK          16   /* Signal Mask (Table 4.2.2-9) */

#define HCSSR_INVALID_15BIT    (-16384)   /* Invalid Value (Table. 4.2.2-11, etc.) */
#define HCSSR_INVALID_13BIT     (-4096)
#define HCSSR_INVALID_11BIT     (-1024)

#define MAX(x,y)    ((x)>(y)?(x):(y))
#define INVALID_VALUE  (-10000)

//static int mid_ = -1;
//static int  ms_ = -1;
static int rec[MAXMS]={0}; /* rec exists bug */
static int mid_decoded[MAXMS] = {0};
//static int icnt = 0;

typedef struct {
    gtime_t gt;                     /* current Epoch Time 1s */
    gtime_t test_gt;                /* Time for testing */
    int week;                       /* msg week */
    int prn;                        /* current Msg. PRN */
    int navsys;                     /* navigation system */
    int prn_chk_cnt;                /* check counter for PRN auto selection */
    int ngnss;                      /* Number of constellation */
    uint8_t buff[HCSSR_BYTELEN];    /* Compact-SSR Message */
    int ibuff;                      /* Indicate the end of buff */
    int satlist[MAXSAT];            /* 0 : invalid, 1... : satno(G01...) */
    int gidlist[MAXSAT];            /* GNSS ID */
    int cellmask[MAXSAT];           /* Cellmask */
    int ncell[MAXSAT];              /* No. of cellmask flags */
    int siglist[HCSSR_MAX_SYS][HCSSR_MAX_SIGMASK];/* 0:Terminate,1...:CODE_xxx */
    int nsat[HCSSR_MAX_SYS];        /* No. of sat */
    int nsig[HCSSR_MAX_SYS];        /* No. of signal */
    int ns;                         /* total No. of */
    int maxframe;                   /* set framelen[first subtype] */
    int frame;                      /* frame counter */
    int tow0;                       /* for Hourly Epoch Time 1s */
    int ep0;                        /* for Hourly Epoch Time 1s regresses check */
    int iod;                        /* IOD SSR */

    int mt;                         /* Message type */
    int mid_;                       /* ID of the message */
    int ms_;                        /* Size of the non-encoded message, in number of pages */
    int rcnt, mcnt;                 /* rec counter, mid counter */
    int icnt;                       /* msg counter */

    int pid;                                /* ID of the transmitted HAS Encoded Page */
    int subtype;                            /* Message type (MT) */
    int has_page[255*53];                   /* Galileo HAS pages */
    int mask_id;                            /* Indicate GPS or Galileo */
    int mask_clkid;                         /* Clock bias correction mask */
    int toh;                                /* Time of hour */
    double gstr;                            /* Message receiving time in GST */
    int nm_idx[HCSSR_MAX_SYS];              /* Navigation message index */
    double dcm[HCSSR_MAX_SYS];              /* Delta clock multiplier */
    int gnss_idx[HCSSR_MAX_SYS];            /* GNSS index: 0 for GPS, 2 for Galileo */
    int cstat;                              /* Status of CSSR */
    int iod_ssr_c[7];                       /* IOD of SSR of message */
} hcssr_t;

hcssr_t _hcssr;

extern const uint8_t RS_matrix[255][32];

const uint8_t gnsstbl[6]={
        SYS_GPS,SYS_GLO,SYS_GAL,SYS_CMP,SYS_QZS,SYS_SBS};

/* SSR validity intervals (Table 23) --------------------------------------*/
static const double ssrvint[16]={
        5,10,15,20,30,60,90,120,180,240,300,600,900,1800,3600,10800
};

/* SSR signal and tracking mode IDs ------------------------------------------*/
static const uint8_t hcssr_sig_gps[16]={
        CODE_L1C,0,0,CODE_L1S,CODE_L1L,CODE_L1X,CODE_L2S,CODE_L2L,
        CODE_L2X,CODE_L2P,0,CODE_L5I, CODE_L5Q, CODE_L5X,0, 0};

static const uint8_t hcssr_sig_gal[16]={
        CODE_L1B,CODE_L1C,CODE_L1X, CODE_L5I, CODE_L5Q,CODE_L5X,CODE_L7I,
        CODE_L7Q, CODE_L7X,CODE_L8I,CODE_L8Q,CODE_L8X,CODE_L6B,CODE_L6C,CODE_L6X, 0};

/* count 16 bit flags --------------------------------------------------------*/
static int flgcnt16(uint16_t flg)
{
    int i,cnt=0;

    for (i=0;i<16;i++) if((flg>>i) & 0x1) cnt++;
    return cnt;
}

/* adjust weekly rollover of gps time ----------------------------------------*/
static void adjweek(gtime_t *gt, double tow)
{
    double tow_p;
    int week;

    /* if no time, get cpu time */
    if (gt->time == 0) *gt = utc2gpst(timeget());
    tow_p = time2gst(*gt, &week);
    if      (tow < tow_p - 302400.0) tow+=604800.0;
    else if (tow > tow_p + 302400.0) tow-=604800.0;
    *gt = gst2time(week, tow);
}

static double decode_sval(unsigned char *buff, int i, int n, double lsb)
{
    int slim=-((1<<(n-1))-1)-1,v;
    v = getbits(buff, i, n);
    return (v==slim) ? INVALID_VALUE:(double)v*lsb;
}

static int findID(int *page, int id, int cnt) {
    int find = 0;
    for (int j = 0; j < cnt; j++) {
        if (page[j] == id) {
            find = 1;
            break;
        }
    }
    return find;
}

static void md2buff(const int *md, uint8_t *buff) {
    int idx = 0;
    for (int i = 0; i < _hcssr.rcnt; i++) {
        for (int j = 0; j < PAGECNT; j++) {
            buff[idx] = (uint8_t)md[i+j*_hcssr.rcnt];
            if (md[i+j*_hcssr.rcnt] > 255 || md[i+j*_hcssr.rcnt] < 0) {
                fprintf(stderr, "GF code overflow!\n");
                exit(-1);
            }
            idx++;
        }
    }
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

static int decode_head(hcssr_t *hc, uint8_t *buff, int *i, double *udint, int msgType) {
    int ui;
    int tow0 = hc->tow0;
    int toh = hc->toh;
    int week = hc->week;
    int tow = 0;
    if (msgType == HCSSR_TYPE_MASK) {
        ui      = 0;
    }
    else {
        ui      = getbitu(buff, *i, 4); *i += 4;
    }
    *udint      = ssrvint[ui];

    int hr = (int) (hc->tow0 / 3600);
    if (tow0 >= 0) {
        tow = tow0 + toh;
        if (week >= 0) {
//            hc->test_gt = gpst2time(hc->week, tow);
            adjweek(&hc->gt, tow);
        }
    }
//    if ((hr * 3600 + toh) <= hc->gstr) {
//        tow = hc->tow0 + toh;
//    }
//    else {
//        tow = (hr - 1) * 3600 + toh;
//    }
//    hc->test_gt = gpst2time(hc->week, tow);

//    if (tow0 >= 0) {
//        cssr->tow = tow0 + toh;
//        if (week >= 0) {
//            cssr->time = gpst2time(week, cssr->tow);
//        }
//    }
    return hc->iod;
}

static void sys2gnssid(int sys, uint16_t *gnss_id) {
//    uint16_t gnss_id;
    if (sys == SYS_GPS) {
        *gnss_id = HCSSR_SYS_GPS;
    }
    else if (sys == SYS_GAL) {
        *gnss_id = HCSSR_SYS_GAL;
    }
    else {
        *gnss_id = -1;
    }
}

static int gnss2sys(uint16_t gnss_id) {
    int sys;
    if (gnss_id > 5) {
        printf("Invalid GNSS ID: %d\n", gnss_id);
        return 0;
    }
    sys = gnsstbl[gnss_id];
    return sys;
}

static int decode_mask(hcssr_t *hc, uint64_t mask, int *satlist, int *gidlist, int *siglist,
                       int *list, int sys, const int len, int msgType) {
    int ns = 0;
    int prn = 0;
    int ofst = msgType==HCSSR_TYPE_MASK?1:0;
    uint16_t gnss_id;
    for (int i = 0; i < len; i++) {
        if ((mask >> (len- 1 - i)) &1) {
            list[ns] = i + ofst;
            if (ofst) { /* Satellite mask */
                prn = satno(sys, list[ns]);
                sys2gnssid(sys, &gnss_id);
                satlist[ns] = prn;
                gidlist[ns] = gnss_id;
                ns++;
            }
            else {  /* Signal mask */
                uint8_t *codes = NULL;
                switch (sys) {
                    case SYS_GPS:   codes = (uint8_t *)hcssr_sig_gps; break;
                    case SYS_GAL:   codes = (uint8_t *)hcssr_sig_gal; break;
                }
                if (codes != NULL) {
                    siglist[ns] = codes[i];
                    ns++;
                }
            }
        }
    }
    return ns;
}

//static void cssrmsg_init(cssr_t *cssr_msg) {
//    cssr_msg->nsig_max = cssr_msg->nsig_total = 0;
//    int i, j;
//    for (i = 0; i < 16; i++) {
//        cssr_msg->gnss_idx[i] = -1;
//    }
//    for (i = 0; i < MAXSYS; i++) {
//        cssr_msg->nm_idx[i] = cssr_msg->nsat_g[i] = 0;
//        cssr_msg->dcm[i] = 1.0;
//    }
//    for (i = 0; i < MAXSAT; i++) {
//        cssr_msg->sys_n[i] = cssr_msg->sat_n[i] = cssr_msg->sat_n_p[i] = cssr_msg->gnss_n[i] = -1;
//        cssr_msg->nsig_n[i] = 0;
//        for (j = 0; j < MAXCODE; j++) {
//            cssr_msg->svsig[i][j] = -1;
//            cssr_msg->sig_n[0][j] = cssr_msg->sig_n[1][j] = cssr_msg->sig_n[2][j] = cssr_msg->sig_n[3][j] = -1;
//            cssr_msg->sig_n_p[0][j] = cssr_msg->sig_n_p[1][j] = cssr_msg->sig_n_p[2][j] = cssr_msg->sig_n_p[3][j] = -1;
//            cssr_msg->pdi[i][j] = -1;
//        }
//    }
//}

static void decode_has_page(hcssr_t *hc, uint8_t *buff, int *rec_) {
    int i, j, k, r_idx;
    int *Dinv, *Md;
    Dinv    = imat(hc->rcnt, hc->rcnt);
    Md      = imat(PAGECNT, hc->rcnt);
//    uint8_t buff[MAXLEN]={0};
    if (_hcssr.rcnt >= _hcssr.ms_) {
        int *D      = imat(hc->rcnt, hc->rcnt);
        int *wd     = imat(PAGECNT, hc->rcnt);

        for (i = 0; i < hc->rcnt; i++) {
            r_idx = rec_[i];
            for (j = 0; j < PAGECNT; j++) {
                wd[j*hc->rcnt + i] = hc->has_page[r_idx + j * 255];
            }
            for (k = 0; k < hc->rcnt; k++) {
                D[k + i * hc->rcnt] = (int)RS_matrix[r_idx][k]; /* Need to implement inverse of GF(256) */
            }
        }
        Dinv    = gf_invert_matrix(D, hc->rcnt); /* inverse index */
        Md      = gf_matrix_multiply(wd,Dinv, PAGECNT, hc->rcnt);
        md2buff(Md, buff);
    }
    free(Dinv);
    free(Md);
}

static void decode_hcssr_mask(hcssr_t *hc, uint8_t *buff, int *i) {
    double udint;
    int iod_ssr = decode_head(hc, buff, i, &udint, HCSSR_TYPE_MASK);
    int sys, nsat, nsig, nsig_s, prn_idx, sig_s_idx, j;
//    int satlist[40]={0};
//    int siglist[16]={0}, siglist_s[16]={0};
    uint16_t ngnss, gnss_id, sigM, sigM_s, cmaf, cellmask;
    uint64_t satM;
    uint8_t *codes = NULL;

    ngnss = getbitu(buff, *i, 4); *i += 4;

    hc->ngnss = ngnss;

    hc->iod = iod_ssr;
    hc->ns  = 0;
//    cssrmsg_init(cssr);
    for (j = 0; j < MAXSAT; j++) {
        hc->satlist[j] = 0;
        hc->gidlist[j] = -1;
        hc->ncell[j] = 0;
        hc->cellmask[j] = 0;
    }
    for (j = 0; j < HCSSR_MAX_SYS; j++) {
        hc->nsig[j] = 0;
        hc->nsat[j] = 0;
        hc->gnss_idx[j] = 0;
        hc->dcm[j] = 0.0;
    }
//    print_stat(gal_h);

    for (j = 0; j < ngnss; j++) {
        int satlist[40]={0};
        int siglist[16]={0}, siglist_s[16]={0};
        gnss_id     = getbitu(buff, *i, 4);                 *i  +=  4;
        satM        = (uint64_t)getbitu(buff, *i, 8)<<32;   *i  +=  8;
        satM       |= (uint64_t)getbitu(buff, *i, 32);      *i  += 32;
        sigM        = getbitu(buff, *i, 16);                *i  += 16;
        cmaf        = getbitu(buff, *i, 1);                 *i  +=  1;
        hc->gnss_idx[j] = gnss_id;

        sys         = gnss2sys(gnss_id);
        nsat        = decode_mask(hc, satM, &hc->satlist[hc->ns], &hc->gidlist[hc->ns], hc->siglist[gnss_id],
                                  satlist, sys, 40, HCSSR_TYPE_MASK);
        nsig        = decode_mask(hc, sigM, &hc->satlist[hc->ns], &hc->gidlist[hc->ns], hc->siglist[gnss_id],
                                  siglist, sys, 16, HCSSR_TYPE_SIGMASK);

        hc->nsat[gnss_id]    = nsat;
        hc->nsig[gnss_id]    = nsig;
//        cssr->nsig_max           = MAX(cssr->nsig_max, nsig);

        switch(sys) {
            case SYS_GPS: codes = (uint8_t *)hcssr_sig_gps; break;
            case SYS_GAL: codes = (uint8_t *)hcssr_sig_gal; break;
        }
        for (int k = 0; k < nsat; k++) {
            if (sys == SYS_QZS) {
                satlist[k] += 192;
            }
            prn_idx = satno(sys, satlist[k]);
//            cssr->sat_n[prn_idx - 1]     = satlist[k];
//            cssr->sys_n[prn_idx - 1]     = sys;
//            cssr->gnss_n[prn_idx - 1]    = gnss_id;
            if (cmaf == 1) {
                /* Subset */
                cellmask = getbitu(buff, *i, nsig); *i += nsig; /* Cell-mask */
                hc->cellmask[hc->ns + k] = cellmask;
                hc->ncell[hc->ns + k] = flgcnt16(cellmask);
                trace(4,"decode_mcssr_mask: k=%d, cellmask=0x%X, ncell=%2d\n",
                      k,cellmask,hc->ncell[hc->ns + k]);
            }
            else {
                /* Might have bug */
                hc->cellmask[hc->ns + k] = (1 << nsig) - 1; /* ex) 4=0xF,5=0x1F */
                hc->ncell[hc->ns + k] = nsig;
            }
        }
        hc->ns += nsat;
        hc->nm_idx[gnss_id] = getbitu(buff, *i, 3); *i += 3;
    }

    *i += 6;
    hc->cstat |= (1 << HCSSR_CTYPE_MASK);
}

static void decode_hcssr_orb(hcssr_t *hc, uint8_t *buff, ssr_t *ssr, int *i) {
    double udint, dx,dy,dz;
    int iod = decode_head(hc, buff, i, &udint, HCSSR_TYPE_OC);
    int n, iode, sat, sys, k;
    int deph[3];

    if (_hcssr.iod != iod) {
        return;
    }

    for (int j = 0; j < hc->ns; j++) {
        n = (hc->gidlist[j]==HCSSR_SYS_GAL)? 10: 8;
        sat = hc->satlist[j];
        sys = satsys(sat, NULL);

        iode    = getbitu(buff, *i, n);     *i+=  n;
        dx      = decode_sval(buff, *i, 13, 0.0025); *i +=13;
        dy      = decode_sval(buff, *i, 12, 0.0080); *i +=12;
        dz      = decode_sval(buff, *i, 12, 0.0080); *i +=12;
//        deph[0] = getbits(buff, *i, 13);    *i+= 13;
//        deph[1] = getbits(buff, *i, 12);    *i+= 12;
//        deph[2] = getbits(buff, *i, 12);    *i+= 12;
        if (dx == INVALID_VALUE ||
            dy == INVALID_VALUE ||
            dz == INVALID_VALUE) continue;

        if (sys&hc->navsys) {
            ssr[sat-1].t0[0]   = hc->gt;
            ssr[sat-1].udi[0]  = udint;
            ssr[sat-1].iod[0]  = iod;
            ssr[sat-1].iode    = iode;
            ssr[sat-1].deph[0] = -dx;
            ssr[sat-1].deph[1] = -dy;
            ssr[sat-1].deph[2] = -dz;
//            ssr[sat-1].deph[0] = deph[0] * (-0.0025);
//            ssr[sat-1].deph[1] = deph[1] * (-0.0080);
//            ssr[sat-1].deph[2] = deph[2] * (-0.0080);
            for(k = 0; k < 3; k++) ssr[sat-1].ddeph[k] = 0.0;
            ssr[sat-1].update=1;
        }
    }

    hc->iod_ssr_c[HCSSR_CTYPE_OC] = iod;
    hc->cstat |= (1 << HCSSR_CTYPE_OC);
}

static void decode_hcssr_clk(hcssr_t *hc, uint8_t *buff, ssr_t *ssr, int *i) {
    double udint;
    int iod = decode_head(hc, buff, i, &udint, HCSSR_TYPE_CC);
    int j, gnss_id, sys, sat, dc;
    uint16_t gnss_idx;
    double dcm, dclk=0.0, dcm_;
//    print_stat(gal_h);

    if (_hcssr.iod != iod) {
        return;
    }

    if ((hc->cstat & (1 << HCSSR_CTYPE_MASK))!=(1 << HCSSR_CTYPE_MASK)) {
        return;
    }

    for (j = 0; j < hc->ngnss; j++) {
        gnss_id = hc->gnss_idx[j];
        dcm     = getbitu(buff, *i, 2);     *i += 2;
        dcm    += 1.0;
        hc->dcm[gnss_id]   = dcm;
    }

    for (j = 0; j < hc->ns; j++) {
        sat = hc->satlist[j];
        sys = satsys(sat, NULL);
        sys2gnssid(sys, &gnss_idx);
        dcm_ = hc->dcm[gnss_idx];

        dclk= decode_sval(buff, *i, 13, 0.0025); *i += 13;
//        dc  = getbits(buff, *i, 13); *i += 13;
        if (dclk == INVALID_VALUE) continue;
        dclk= dclk * dcm_;

        if (sys&hc->navsys) {
            ssr[sat-1].t0[1]   = hc->gt;
            ssr[sat-1].udi[1]  = udint;
            ssr[sat-1].iod[1]  = iod;
            ssr[sat-1].dclk[0] = dclk;
            ssr[sat-1].dclk[1] = 0.0;
            ssr[sat-1].dclk[2] = 0.0;
            ssr[sat-1].update=1;
        }
    }

    hc->iod_ssr_c[HCSSR_CTYPE_CC] = iod;
    hc->cstat |= (1 << HCSSR_CTYPE_CC);
}

static void decode_hcssr_subclk(hcssr_t *hc, uint8_t *buff, ssr_t *ssr, int *i) {
    double udint;
    int iod_ssr = decode_head(hc, buff, i, &udint, HCSSR_TYPE_CC);

}

static void decode_hcssr_cbias(hcssr_t *hc, uint8_t *buff, ssr_t *ssr, int *i) {
    double udint;
    int iod = decode_head(hc, buff, i, &udint, HCSSR_TYPE_CB);
    int j, k, m, sat, nsig, mask, flg, sys;
    double cbias[MAXCODE], cb;
    int gnss_id;
    char satid[8];

//    print_stat(gal_h);
    for (j = 0; j < hc->ns; j++) {
        for (k=0;k<MAXCODE;k++) cbias[k]=0.0;

//        sys2gnssid(hc->gidlist[j], &gnss_id);
        gnss_id = hc->gidlist[j];
        if (gnss_id == -1) continue;
        sat = hc->satlist[j];
        satno2id(sat, satid);
        sys = satsys(sat, NULL);
        nsig = hc->nsig[gnss_id];
        mask = 1 << (nsig - 1);
        for (k = 0; k < nsig; k++) {
            if((flg = (hc->cellmask[j] & mask))) {
                cb = decode_sval(buff, *i, 11, 0.02); *i += 11;
//                cb = getbits(buff, *i, 11);   *i+=11; /* Code Bias */

                if(sat == 0) continue; /* unsupprted sat */
                if(cb == INVALID_VALUE) continue; /* invalid value */
                trace(4,"decode_hcssr_cb :%s,i=%4d,j=%3d,k=%2d,sat=%s,flg=0x%2X,sig=%2d,cb=%6.2f\n",
                      time_str(_hcssr.gt,3),i,j,k,satid,flg,hc->siglist[hc->gidlist[j]][k],cb);

                cbias[hc->siglist[hc->gidlist[j]][k]-1] = cb;
            }
            mask >>= 1;
        }
        if (sys&hc->navsys) {
            ssr[sat-1].t0[4]   = hc->gt;
            ssr[sat-1].udi[4]  = udint;
            ssr[sat-1].iod[4]  = iod;
            for (m=0;m<MAXCODE;m++) ssr[sat-1].cbias[m]=(float)cbias[m];
            ssr[sat-1].update=1;
        }
    }

    hc->iod_ssr_c[HCSSR_CTYPE_CB] = iod;
    hc->cstat |= (1 << HCSSR_CTYPE_CB);
}

static void decode_hcssr_pbias(hcssr_t *hc, uint8_t *buff, ssr_t *ssr, int *i) {
    double udint;
    int iod = decode_head(hc, buff, i, &udint, HCSSR_TYPE_PB);
    int j, k, sat, nsig, mask, pb, flg, sys, gnss_id;
    double pbias[MAXCODE];
    uint32_t pdi;

    for (j = 0; j < hc->ns; j++) {
        for (k=0;k<MAXCODE;k++) pbias[k]=0.0;

//        sys2gnssid(hc->gidlist[j], &gnss_id);
        gnss_id = hc->gidlist[j];
        if (gnss_id == -1) continue;
        sat = hc->satlist[j];
        sys = satsys(sat, NULL);
        nsig = hc->nsig[gnss_id];
        mask = 1 << (nsig - 1);
        for (k = 0; k < nsig; k++) {
            if((flg = (hc->cellmask[j] & mask))) {
                pb  = getbits(buff, *i, 11);        *i+=11; /* Code Bias */
                pdi = getbitu(buff, *i, 2);         *i+= 2;

                if(sat == 0) continue; /* unsupprted sat */
                if(pb == HCSSR_INVALID_11BIT) continue; /* invalid value */

                pbias[hc->siglist[hc->gidlist[j]][k]-1] = pb * 0.01;
            }
            mask >>= 1;
        }
        if(sys&hc->navsys) {
            ssr[sat-1].t0[5]    = hc->gt;
            ssr[sat-1].udi[5]   = udint;
            ssr[sat-1].iod[5]   = iod;
            ssr[sat-1].yaw_ang  = 0.0;
            ssr[sat-1].yaw_rate = 0.0;
            /* Note. Invert the value based on the process in corr_phase_bias_ssr() TODO?? */
            for (k=0;k<MAXCODE;k++) ssr[sat-1].pbias[k] = -(float)pbias[k];
            ssr[sat-1].update=1;
        }
    }

    hc->iod_ssr_c[HCSSR_CTYPE_PB] = iod;
    hc->cstat |= (1 << HCSSR_CTYPE_PB);
}

static void decode_has_msg(hcssr_t *hc, rtcm_t *rtcm, uint8_t *buff) {
    if (hc->mt != 1) {
        printf("Invalid message type: %d\n", hc->mt);
        return;
    }
    uint32_t toh, flag, res, iod_ssr;
    int i = 0, mask;
    toh         = getbitu(buff, i, 12); i   += 12;
    flag        = getbitu(buff, i, 6);  i   +=  6;
    res         = getbitu(buff, i, 4);  i   +=  4;
    mask        = getbitu(buff, i, 5);  i   +=  5;
    iod_ssr     = getbitu(buff, i, 5);  i   +=  5;

    hc->toh      = toh;
    hc->iod      = iod_ssr;

    if (toh >= 3600) {
        printf("Invalid time of hour: %d\n", toh);
        return;
    }
    if ((flag >> 5) &1) {   /* Mask block */
        hc->subtype = HCSSR_TYPE_MASK;
        hc->mask_id          = mask;
        decode_hcssr_mask(hc, buff, &i);
    }
    if ((flag >> 4) &1) {   /* Orbit correction block */
        hc->subtype = HCSSR_TYPE_OC;
        decode_hcssr_orb(hc, buff, rtcm->ssr, &i);
    }
    if ((flag >> 3) &1) {   /* Clock full-set correction block */
        hc->subtype = HCSSR_TYPE_CC;
        hc->mask_clkid       = mask;
        decode_hcssr_clk(hc, buff, rtcm->ssr, &i);
    }
    if ((flag >> 2) &1) {   /* Clock subset correction block */
        decode_hcssr_subclk(hc, buff, rtcm->ssr, &i);
    }
    if ((flag >> 1) &1) {   /* Code bias block */
        hc->subtype = HCSSR_TYPE_CB;
        decode_hcssr_cbias(hc, buff, rtcm->ssr, &i);
    }
    if ((flag >> 0) &1) {   /* Phase bias block */
        hc->subtype = HCSSR_TYPE_PB;
        decode_hcssr_pbias(hc, buff, rtcm->ssr, &i);
    }
    if ((hc->cstat & 0xf) == 0xf) {
        rtcm->has_time = hc->gt;
    }
}

static int decoder_has(hcssr_t *hc, rtcm_t *rtcm) {
    int j, ret=0;
    uint8_t buff[MAXLEN]={0};
    if (hc->rcnt >= hc->ms_) {

        decode_has_page(hc, buff, rec);
        decode_has_msg(hc, rtcm, buff);

        mid_decoded[hc->mcnt] = hc->mid_;
        hc->mcnt += 1;
        hc->mid_ = -1;
        for (j = 0; j < MAXMS; j++) rec[j] = 0;
        hc->rcnt = 0;
        if (hc->mcnt > 10) {    /* mcnt check re-initialization */
            /* Might have bugs */
            int tmp[MAXMS];
            memcpy(tmp,mid_decoded,sizeof(int)*MAXMS);
            for (j = 0; j < MAXMS-1; j++) {
                if (j < 10) {
                    mid_decoded[j] = tmp[j + 1];
                }
                else mid_decoded[j] = 0;
            }
            hc->mcnt = 10;
        }
        ret = 10;
    }
    else {
        /* May have bug 20240208 */
        hc->icnt += 1;
        if ((hc->icnt > 2*hc->ms_) && hc->mid_ != -1) {
            hc->icnt = 0;
            hc->mid_ = -1;
            for (j = 0; j < MAXMS; j++) rec[j] = 0;
            hc->rcnt = 0;
        }
    }
    return ret;
}

static int decode_galrawE6b(hcssr_t *hc) {
    int i = 14, j;
    uint32_t dummy_page       = getbitu(hc->buff, i, 24);
    if (dummy_page == 11484099) { /* Hex: 0xaf3bc3 = dummy page */
        return 0;
    }
    uint32_t hass, res;
    hass                = getbitu(hc->buff, i, 2);  i += 2;
    res                 = getbitu(hc->buff, i, 2);  i += 2;
    if (hass >= 2) {
        return 0;
    }
    int mt, mid, ms, pid;
    uint32_t page[PAGECNT] = {0};
    mt                  = getbitu(hc->buff, i, 2);  i += 2; /* Message type */
    mid                 = getbitu(hc->buff, i, 5);  i += 5; /* ID of the transmitted HAS Encoded Page */
    ms                  = getbitu(hc->buff, i, 5);  i += 5; /* Size of the non-encoded message */
    ms += 1;
    pid                 = getbitu(hc->buff, i, 8);  i += 8; /* ID of the transmitted HAS Encoded Page */
    pid -= 1;
    hc->mt              = mt;

    if (hc->mid_ == -1 && !findID(mid_decoded, mid, hc->mcnt)) {
        hc->mid_ = mid;
        hc->ms_  = ms;
    }
    if (mid == hc->mid_ && !findID(rec, pid, hc->rcnt)) {
        for (j = 0; j < PAGECNT; j++) {
            page[j] = getbitu(hc->buff, i, 8); i += 8;
            hc->has_page[pid + j * 255] = page[j];
        }
        rec[hc->rcnt] = pid;
        hc->rcnt++;         /* Might have bug, check size */
    }
    return 1;
}

/* input HAS E6 message from file -------------------------------------------
* fetch next Galileo E6B message and input a messsage from file
* args   : rtcm_t *rtcm IO   rtcm control struct
*          FILE  *fp    I    file pointer
* return : status (-2: end of file, -1...10: same as input_qzssl6())
* note   : same as input_qzssl6()
*-----------------------------------------------------------------------------*/
extern int input_gale6f(rtcm_t *rtcm, FILE *fp)
{
    int i,ret=0;

    char buff[1024], sys;
    int week, ssr_time, ssr_timep, prn, rev[2], ncssr=0;

    trace(4,"input_gale6f\n");

    for (i=0;i<4096;i++) {
        char navstr[1024];
        if (!fgets(buff, sizeof(buff), fp) ||
            sscanf(buff, "%d %d %c%d %d %d %s", &week, &ssr_time,
                   &sys, &prn, &rev[0], &rev[1], navstr) < 7) {
            return -2;
        }
        if (ncssr != 0 && ssr_timep != ssr_time) break;
        if (sys != 'E') continue;
        ssr_timep = ssr_time;
        _hcssr.week = week;
        _hcssr.tow0 = (int) (ssr_time / 3600) * 3600;
        _hcssr.gstr = time2gst(gpst2time(week, ssr_time), &week);

        StrToHex(_hcssr.buff, navstr);
        if (decode_galrawE6b(&_hcssr)) {
            ncssr++;
        }
    }
    if (ncssr) {
        ret = decoder_has(&_hcssr, rtcm);
    }
    return ret;
}

/* initialize MADOCA-PPP CSSR control ----------------------------------------
* initialize MADOCA-PPP CSSR control struct
* args   : gtime_t *gt   I    GPST for week number determination
* return : none
*-----------------------------------------------------------------------------*/
extern int init_hcssr(gtime_t gt, rtcm_t *rtcm)
{
    char *p, nav_buff[100];
    int has_flg = 0;
    _hcssr.gt    = gt; /* for week number determination */
//    _hcssr.test_gt = gt;
    _hcssr.prn   = -1; /* invalid value */
    _hcssr.tow0  = -1; /* invalid value */
    _hcssr.week  = -1; /* invalid value */
    _hcssr.frame =  0; /* initial value */
    _hcssr.mid_  = -1;
    _hcssr.ms_   = -1;
    _hcssr.rcnt  = _hcssr.mcnt = _hcssr.icnt = 0;
    _hcssr.navsys=  0;
    _hcssr.cstat =  0;
    _hcssr.mask_id= -1;
    _hcssr.mask_clkid= -1;
    for (int i=0;i<53;i++) {
        for (int j=0;j<255;j++) {
            _hcssr.has_page[i+j*53]=0;
        }
    }
    strcpy(nav_buff, rtcm->opt);
    for (p=strtok(nav_buff," ");p;p=strtok(NULL," ")) {
        if (strstr(p, "-has")) {
            _hcssr.navsys = atoi(strtok(NULL," "));
            has_flg = 1;
            break;
        }
        else
            continue;
    }
    return has_flg;
}
/* Galileo HAS-PPP bias code selection  -------------------------------------------
* select HAS-PPP code bias, phase bias code from observation code
* args   : int sys  I    navigation system
*          int code I    observation code
* return : HAS-PPP CB,PB code
* note   : ref [1] section 5.5.3.1 Applicable Signals of Code/Phase Bias
*-----------------------------------------------------------------------------*/
extern int hcssr_sel_biascode(int sys, int code)
{
    if (sys&_hcssr.navsys) {
        switch (sys) {
            case SYS_GPS:
                switch(code) {
                    case CODE_L1C: return CODE_L1C; /* L1 C/A */
                    case CODE_L1S: return CODE_L1S; /* L1C(D) */
                    case CODE_L1L: return CODE_L1L; /* L1C(P) */
                    case CODE_L1X: return CODE_L1X; /* L1C(D+P) */
                    case CODE_L2S: return CODE_L2S; /* L2C(M) */
                    case CODE_L2L: return CODE_L2L; /* L2C(L) */
                    case CODE_L2X: return CODE_L2X; /* L2C(M+L) */
                    case CODE_L2W:                  /* L2W */
                    case CODE_L2P: return CODE_L2P; /* L2P */
                    case CODE_L5I: return CODE_L5I; /* L5I */
                    case CODE_L5Q: return CODE_L5Q; /* L5Q */
                    case CODE_L5X: return CODE_L5X; /* L5X */
                }
                break;
            case SYS_GAL:
                switch (code) {
                    case CODE_L1C: return CODE_L1C; /* E1C */
                    case CODE_L1B: return CODE_L1B; /* E1B */
                    case CODE_L1X: return CODE_L1X; /* E1B+C */
                    case CODE_L5I: return CODE_L5I; /* E5aI */
                    case CODE_L5Q: return CODE_L5Q; /* E5aQ */
                    case CODE_L5X: return CODE_L5X; /* E5aI+Q */
                    case CODE_L7I: return CODE_L7I; /* E5bI */
                    case CODE_L7Q: return CODE_L7Q; /* E5bQ */
                    case CODE_L7X: return CODE_L7X; /* E5bI+Q */
                    case CODE_L8I: return CODE_L8I; /* E5abI */
                    case CODE_L8Q: return CODE_L8Q; /* E5abQ */
                    case CODE_L8X: return CODE_L8X; /* E5abI+Q */
                    case CODE_L6B: return CODE_L6B; /* E6B */
                    case CODE_L6C: return CODE_L6C; /* E6C */
                    case CODE_L6X: return CODE_L6X; /* E6B+C */
                }
                break;
        }
    }
    return CODE_NONE;
}

/* Galileo HAS-PPP correction consistency check  ---------------------------------
* check if HAS-PPP mask of orb and clk is the same
* args   : int sat  I    sat no.
* return : HAS-PPP  true (1) or false (0)
* note   : the mask of orb and clk should be the same
*-----------------------------------------------------------------------------*/
extern int hcssr_sel_iodc() {
    if (_hcssr.mask_id == _hcssr.mask_clkid &&
        _hcssr.mask_id != -1) {
        return 1;
    }
    else return 0;
}

/* Galileo satellite system selection  -----------------------------------------------
* select MADOCA, B2b or HAS
* args   : int sys  I    navigation system
* return : -1: None 0:MADOCA-PPP 1:HAS-PPP 2:B2b-PPP
*-----------------------------------------------------------------------------*/
extern int sys_sel_gal(int sys)
{
    if (sys&_hcssr.navsys) {
        return 1;
    }
    else {
        return -1;
    }
}
/* Galileo satellite system modification  -------------------------------------
* change navsys, discard GPS
* args   : none
* return : -1: None 0:MADOCA-PPP 1:HAS-PPP 2:B2b-PPP
*-----------------------------------------------------------------------------*/
extern void hcssr_sys_mod()
{
    _hcssr.navsys -= 1;
}