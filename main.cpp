/*------------------------------------------------------------------------------
* rnx2rtkp.c : read rinex obs/nav files and compute receiver positions
*
*          Copyright (C) 2007-2016 by T.TAKASU, All rights reserved.
*
* version : $Revision: 1.1 $ $Date: 2008/07/17 21:55:16 $
* history : 2007/01/16  1.0 new
*           2007/03/15  1.1 add library mode
*           2007/05/08  1.2 separate from postpos.c
*           2009/01/20  1.3 support rtklib 2.2.0 api
*           2009/12/12  1.4 support glonass
*                           add option -h, -a, -l, -x
*           2010/01/28  1.5 add option -k
*           2010/08/12  1.6 add option -y implementation (2.4.0_p1)
*           2014/01/27  1.7 fix bug on default output time format
*           2015/05/15  1.8 -r or -l options for fixed or ppp-fixed mode
*           2015/06/12  1.9 output patch level in header
*           2016/09/07  1.10 add option -sys
*-----------------------------------------------------------------------------*/
#include <stdarg.h>
#include <iostream>
#include "include/rtklib.h"
#include <iostream>

#define PROGNAME    "rnx2rtkp"          /* program name */
#define MAXFILE     16                  /* max number of input files */

/* help text -----------------------------------------------------------------*/
static const char *help[]={
        "",
        " usage: rnx2rtkp [option]... file file [...]",
        "",
        " Read RINEX OBS/NAV/GNAV/HNAV/CLK, SP3, SBAS message log files and ccompute ",
        " receiver (rover) positions and output position solutions.",
        " The first RINEX OBS file shall contain receiver (rover) observations. For the",
        " relative mode, the second RINEX OBS file shall contain reference",
        " (base station) receiver observations. At least one RINEX NAV/GNAV/HNAV",
        " file shall be included in input files. To use SP3 precise ephemeris, specify",
        " the path in the files. The extension of the SP3 file shall be .sp3 or .eph.",
        " All of the input file paths can include wild-cards (*). To avoid command",
        " line deployment of wild-cards, use \"...\" for paths with wild-cards.",
        " Command line options are as follows ([]:default). A maximum number of",
        " input files is currently set to 16. With -k option, the",
        " processing options are input from the configuration file. In this case,",
        " command line options precede options in the configuration file.",
        "",
        " -?        print help",
        " -k file   input options from configuration file [off]",
        " -o file   set output file [stdout]",
        " -ts ds ts start day/time (ds=y/m/d ts=h:m:s) [obs start time]",
        " -te de te end day/time   (de=y/m/d te=h:m:s) [obs end time]",
        " -ti tint  time interval (sec) [all]",
        " -p mode   mode (0:single,1:dgps,2:kinematic,3:static,4:static-start,",
        "                 5:moving-base,6:fixed,7:ppp-kinematic,8:ppp-static,9:ppp-fixed) [2]",
        " -m mask   elevation mask angle (deg) [15]",
        " -sys s[,s...] nav system(s) (s=G:GPS,R:GLO,E:GAL,J:QZS,C:BDS,I:IRN) [G|R]",
        " -f freq   number of frequencies for relative mode (1:L1,2:L1+L2,3:L1+L2+L5) [2]",
        " -v thres  validation threshold for integer ambiguity (0.0:no AR) [3.0]",
        " -b        backward solutions [off]",
        " -c        forward/backward combined solutions [off]",
        " -i        instantaneous integer ambiguity resolution [off]",
        " -h        fix and hold for integer ambiguity resolution [off]",
        " -bl bl,std baseline distance and stdev",
        " -e        output x/y/z-ecef position [latitude/longitude/height]",
        " -a        output e/n/u-baseline [latitude/longitude/height]",
        " -n        output NMEA-0183 GGA sentence [off]",
        " -g        output latitude/longitude in the form of ddd mm ss.ss' [ddd.ddd]",
        " -t        output time in the form of yyyy/mm/dd hh:mm:ss.ss [sssss.ss]",
        " -u        output time in utc [gpst]",
        " -d col    number of decimals in time [3]",
        " -s sep    field separator [' ']",
        " -r x y z  reference (base) receiver ecef pos (m) [average of single pos]",
        "           rover receiver ecef pos (m) for fixed or ppp-fixed mode",
        " -l lat lon hgt reference (base) receiver latitude/longitude/height (deg/m)",
        "           rover latitude/longitude/height for fixed or ppp-fixed mode",
        " -y level  output soltion status (0:off,1:states,2:residuals) [0]",
        " -x level  debug trace level (0:off) [0]"
};
/* show message --------------------------------------------------------------*/
extern int showmsg(const char *format, ...)
{
    va_list arg;
    va_start(arg,format); vfprintf(stderr,format,arg);  va_end(arg);
    fflush(stderr);
    fprintf(stderr,"\r");
    return 0;
}
extern void settspan(gtime_t ts, gtime_t te) {}
extern void settime(gtime_t time) {}

/* print help ----------------------------------------------------------------*/
static void printhelp(void)
{
    int i;
    for (i=0;i<(int)(sizeof(help)/sizeof(*help));i++) fprintf(stderr,"%s\n",help[i]);
    exit(0);
}
/* rnx2rtkp main -------------------------------------------------------------*/
int main(int argc, const char **argv)
{
    prcopt_t prcopt=prcopt_default;
    solopt_t solopt=solopt_default;
    filopt_t filopt={""};
    gtime_t ts={0},te={0};
    double tint=0.0,es[]={2000,1,1,0,0,0},ee[]={2000,12,31,23,59,59},pos[3];
    int i,j,n,ret,ni=0;
    std::string infile_str[MAXFILE], outfile_str, imufile_str;
    char *infile[MAXFILE],*outfile,*imufile;

    const int freq_nums_l1l2  [MAXFREQ]={1,2,0,0,0};
    const int freq_nums_l1l5  [MAXFREQ]={1,5,0,0,0};
    const int freq_nums_l1l2l5[MAXFREQ]={1,2,5,0,0};
    const int freq_nums_l1l5l2[MAXFREQ]={1,5,2,0,0};

    const int freq_nums_e1e5a     [MAXFREQ]={1,5,0,0,0};
    const int freq_nums_e1e5b     [MAXFREQ]={1,7,0,0,0};
    const int freq_nums_e1e6      [MAXFREQ]={1,6,0,0,0};
    const int freq_nums_e1e5ae5be6[MAXFREQ]={1,5,7,6,0};
    const int freq_nums_e1e5ae6e5b[MAXFREQ]={1,5,6,7,0};

    const int freq_nums_b1b3   [MAXFREQ]={2,6,0,0,0};
    const int freq_nums_b1b2i  [MAXFREQ]={2,7,0,0,0};
    const int freq_nums_b1b2a  [MAXFREQ]={2,5,0,0,0};
    const int freq_nums_b1b3b2i[MAXFREQ]={2,6,7,0,0};
    const int freq_nums_b1b3b2a[MAXFREQ]={2,6,5,0,0};

    int num_arg = 0, port = 0;
    const char *arg[99];
    /* static config */
//    argc = 21;
    arg[num_arg++] = "rnx2rtkp";
//    arg[num_arg++] = "-k";
//    arg[num_arg++] = "../config/ppp_kine_triple.conf";
//    arg[num_arg++] = "../data/20240601/SEPT0601.24O";
//    arg[num_arg++] = "../data/20240601/BRD400DLR_S_20241530000_01D_MN.rnx";
//    arg[num_arg++] = "../data/20240601/sbf_B2bE6BL6E_0601.log";
//    arg[num_arg++] = "-o";
//    arg[num_arg++] = "../data/20240601/mdc_triple_kine.pos";

    arg[num_arg++]  = "-k";
    arg[num_arg++]  = "../config/ppprtk_kine_triple.conf";
    arg[num_arg++]  = "../data/TEXCUP/20190512 Rover/SEPT1320.19O";
    arg[num_arg++]  = "../data/TEXCUP/20190512 Rover/BRDC00IGS_R_20191320000_01D_MN.rnx";
    arg[num_arg++]  = "../data/TEXCUP/20190512 Rover/cnt20530.sp3";
    arg[num_arg++]  = "../data/TEXCUP/20190512 Rover/cnt20530.clk";
    arg[num_arg++]  = "../data/TEXCUP/20190512 Rover/cnt20530.bia";
    arg[num_arg++]  = "../data/TEXCUP/20190512 Rover/GFZ0MGXRAP_20191320000_01D_01D_ERP.ERP";
    arg[num_arg++]  = "../data/TEXCUP/20190512 Rover/ut_ppprtk_fgo_dcs.pos.fgo";
    arg[num_arg++]  = "-o";
    arg[num_arg++]  = "../data/TEXCUP/20190512 Rover/ut_ppprtk_dcs_test_2.pos";
    arg[num_arg++]  = "../data/TEXCUP/20190512 Base/utae_base_ar_triple_0512_hold.pos.atm";

    // arg[num_arg++] = "-k";
    // arg[num_arg++] = "../config/pppins_Allan_mdc.conf";
    // arg[num_arg++] = "../data/mdc/Route7.23O";
    // arg[num_arg++] = "../data/mdc/BRDM00DLR_S_20231460000_01D_MN.rnx";
    // arg[num_arg++] = "../data/mdc/ssr22635.rtcm3";
    // arg[num_arg++] = "-o";
    // arg[num_arg++] = "../data/mdc/Route7_0526_DC_ZUPT_test.pos";

    // arg[num_arg++]  = "-k";
    // arg[num_arg++]  = "../config/ppp_kine_triple.conf";
    // arg[num_arg++]  = "../data/TEXCUP/20190509 Rover/SEPT1290.19O";
    // arg[num_arg++]  = "../data/TEXCUP/20190509 Rover/BRDC00IGS_R_20191290000_01D_MN.rnx";
    // arg[num_arg++]  = "../data/TEXCUP/20190509 Rover/cnt20524.sp3";
    // arg[num_arg++]  = "../data/TEXCUP/20190509 Rover/cnt20524.clk";
    // arg[num_arg++]  = "../data/TEXCUP/20190509 Rover/cnt20524.bia";
    // arg[num_arg++]  = "../data/TEXCUP/20190509 Rover/GFZ0MGXRAP_20191290000_01D_01D_ERP.ERP";
    // arg[num_arg++]  = "-o";
    // arg[num_arg++]  = "../data/TEXCUP/20190509 Rover/ut_ppprtk_triple_test11.pos";
//    arg[num_arg++]  = "-r";
//    arg[num_arg++]  = "-7.420804668541522e+05"; /* L1 apc */
//    arg[num_arg++]  = "-5.462030943050045e+06";
//    arg[num_arg++]  = "3.198338995569936e+06";

    prcopt.mode  =PMODE_KINEMA;
    prcopt.navsys=0;
    prcopt.refpos=1;
    prcopt.glomodear=1;
    for (i=0;i<MIONO_MAX_PRN;i++) prcopt.l6dpath[i]=nullptr;
    solopt.timef=0;
    sprintf(solopt.prog ,"%s ver.%s %s",PROGNAME,VER_RTKLIB,PATCH_LEVEL);
    sprintf(filopt.trace,"%s.trace",PROGNAME);

    prcopt.pppsig[0]=2;
    prcopt.pppsig[1]=2;
    prcopt.pppsig[2]=3;
    prcopt.pppsig[3]=2;
    prcopt.pppsig[4]=2;

    /* load options from configuration file */
    for (i=1;i<num_arg;i++) {
        if (!strcmp(arg[i],"-k")&&i+1<num_arg) {
            resetsysopts();
            if (!loadopts(arg[++i],sysopts)||!loadopts(arg[i],insopts)) return -1;
            getsysopts(&prcopt,&solopt,&filopt);
        }
    }
    for (i=1,n=0;i<num_arg;i++) {
        if      (!strcmp(arg[i],"-o")&&i+1<num_arg) outfile_str=arg[++i];
        else if (!strcmp(arg[i],"-ts")&&i+2<num_arg) {
            sscanf(arg[++i],"%lf/%lf/%lf",es,es+1,es+2);
            sscanf(arg[++i],"%lf:%lf:%lf",es+3,es+4,es+5);
            ts=epoch2time(es);
        }
        else if (!strcmp(arg[i],"-te")&&i+2<num_arg) {
            sscanf(arg[++i],"%lf/%lf/%lf",ee,ee+1,ee+2);
            sscanf(arg[++i],"%lf:%lf:%lf",ee+3,ee+4,ee+5);
            te=epoch2time(ee);
        }
        else if (!strcmp(arg[i],"-ti")&&i+1<num_arg) tint=atof(arg[++i]);
        else if (!strcmp(arg[i],"-k")&&i+1<num_arg) {++i; continue;}
        else if (!strcmp(arg[i],"-p")&&i+1<num_arg) prcopt.mode=atoi(arg[++i]);
        else if (!strcmp(arg[i],"-f")&&i+1<num_arg) prcopt.nf=atoi(arg[++i]);
//        else if (!strcmp(argv[i],"-sys")&&i+1<argc) {
//            prcopt.navsys=0;
//            for (p=argv[++i];*p;p++) {
//                switch (*p) {
//                    case 'G': prcopt.navsys|=SYS_GPS;break;
//                    case 'R': prcopt.navsys|=SYS_GLO;break;
//                    case 'E': prcopt.navsys|=SYS_GAL;break;
//                    case 'J': prcopt.navsys|=SYS_QZS;break;
//                    case 'C': prcopt.navsys|=SYS_CMP;break;
//                    case 'I': prcopt.navsys|=SYS_IRN;break;
//                }
//                if (!(p=strchr(p,','))) break;
//            }
//        }
        else if (!strcmp(arg[i],"-m")&&i+1<num_arg) prcopt.elmin=atof(arg[++i])*D2R;
        else if (!strcmp(arg[i],"-v")&&i+1<num_arg) prcopt.thresar[0]=atof(arg[++i]);
        else if (!strcmp(arg[i],"-s")&&i+1<num_arg) strcpy(solopt.sep,arg[++i]);
        else if (!strcmp(arg[i],"-d")&&i+1<num_arg) solopt.timeu=atoi(arg[++i]);
        else if (!strcmp(arg[i],"-b")) prcopt.soltype=1;
        else if (!strcmp(arg[i],"-c")) prcopt.soltype=2;
        else if (!strcmp(arg[i],"-i")) prcopt.modear=2;
        else if (!strcmp(arg[i],"-h")) prcopt.modear=3;
        else if (!strcmp(arg[i],"-t")) solopt.timef=1;
        else if (!strcmp(arg[i],"-u")) solopt.times=TIMES_UTC;
        else if (!strcmp(arg[i],"-e")) solopt.posf=SOLF_XYZ;
        else if (!strcmp(arg[i],"-a")) solopt.posf=SOLF_ENU;
        else if (!strcmp(arg[i],"-n")) solopt.posf=SOLF_NMEA;
        else if (!strcmp(arg[i],"-g")) solopt.degf=1;
        else if (!strcmp(arg[i],"-bl")&&i+2<num_arg) {
            for (j=0;j<2;j++) prcopt.baseline[j]=atof(arg[++i]);
        }
        else if (!strcmp(arg[i],"-r")&&i+3<num_arg) {
            prcopt.refpos=prcopt.rovpos=0;
            for (j=0;j<3;j++) prcopt.rb[j]=atof(arg[++i]);
            matcpy(prcopt.ru,prcopt.rb,3,1);
        }
        else if (!strcmp(arg[i],"-l")&&i+3<num_arg) {
            prcopt.refpos=prcopt.rovpos=0;
            for (j=0;j<3;j++) pos[j]=atof(arg[++i]);
            for (j=0;j<2;j++) pos[j]*=D2R;
            pos2ecef(pos,prcopt.rb);
            matcpy(prcopt.ru,prcopt.rb,3,1);
        }
        else if (!strcmp(arg[i],"-mdciono")&&i+1<argc) {
            if (ni<MIONO_MAX_PRN) prcopt.l6dpath[ni++]=arg[++i];
            else {
                showmsg("error : input MADOCA-PPP L6D archive file must be less than 4 files");
                return -2;
            }
        }
        else if (!strcmp(arg[i],"-ionocorr")) prcopt.ionocorr=1;
        else if (!strcmp(arg[i],"-y")&&i+1<num_arg) solopt.sstat=atoi(arg[++i]);
        else if (!strcmp(arg[i],"-x")&&i+1<num_arg) solopt.trace=atoi(arg[++i]);
        else if (*arg[i]=='-') printhelp();
        else if (n<MAXFILE) infile_str[n++]=arg[i];
    }
    if (!prcopt.navsys) {
        prcopt.navsys=SYS_GPS|SYS_GLO;
    }
    if (prcopt.ionocorr) {
        prcopt.ionoopt=IONOOPT_EST;
    }
    if (prcopt.modear>=ARMODE_CONT) {
        prcopt.ionoopt=IONOOPT_EST;
    }
    switch (prcopt.pppsig[0]) {
        case 0: set_obsdef(SYS_GPS,freq_nums_l1l2  ); break;
        case 1: set_obsdef(SYS_GPS,freq_nums_l1l5  ); break;
        case 2: set_obsdef(SYS_GPS,freq_nums_l1l2l5); break;
    }
    switch (prcopt.pppsig[1]) {
        case 0: set_obsdef(SYS_QZS,freq_nums_l1l5  ); break;
        case 1: set_obsdef(SYS_QZS,freq_nums_l1l2  ); break;
        case 2: set_obsdef(SYS_QZS,freq_nums_l1l5l2); break;
    }
    switch (prcopt.pppsig[2]) {
        case 0: set_obsdef(SYS_GAL,freq_nums_e1e5a   ); break;
        case 1: set_obsdef(SYS_GAL,freq_nums_e1e5b   ); break;
        case 2: set_obsdef(SYS_GAL,freq_nums_e1e6    ); break;
        case 3: set_obsdef(SYS_GAL,freq_nums_e1e5ae5be6); break;
        case 4: set_obsdef(SYS_GAL,freq_nums_e1e5ae6e5b); break;
    }
    switch (prcopt.pppsig[3]) {
        case 0: set_obsdef(SYS_BD2,freq_nums_b1b3   ); break;
        case 1: set_obsdef(SYS_BD2,freq_nums_b1b2i  ); break;
        case 2: set_obsdef(SYS_BD2,freq_nums_b1b3b2i); break;
    }
    switch (prcopt.pppsig[4]) {
        case 0: set_obsdef(SYS_CMP,freq_nums_b1b3   ); break;
        case 1: set_obsdef(SYS_CMP,freq_nums_b1b2a  ); break;
        case 2: set_obsdef(SYS_CMP,freq_nums_b1b3b2a); break;
    }
    if (n<=0) {
        showmsg("error : no input file");
        return -2;
    }
    for (i = 0; i < n; i++) {
        infile[i] = infile_str[i].data();
    }
    outfile = outfile_str.data();

    /* GNSS mode */
    if (prcopt.mode<=PMODE_PPP_KINEMA_GRAPH) {
        ret=postpos(ts,te,tint,0.0,&prcopt,&solopt,&filopt,infile,n,outfile,"","");
    }

    if (!ret) fprintf(stderr,"%40s\r","");

    printf("Hello world\n");
    return ret;
}