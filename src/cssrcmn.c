//
// Created by User on 2024/4/29.
//
#include "../include/rtklib.h"

static uint8_t hex_to_int(char c) {
    if (c >= '0' && c <= '9') {
        return c - '0';
    } else if (c >= 'A' && c <= 'F') {
        return 10 + c - 'A';
    } else if (c >= 'a' && c <= 'f') {
        return 10 + c - 'a';
    }
    // Handle invalid characters
    return 0;
}

static void str_hex(const char *nav, uint8_t *nav_t) {
    int length = 0, j = 0;
    uint8_t hex_high, hex_low;
    while (nav[length] != '\0') {
        length++;
    }

    for (int i = 0; i < length; i += 2) {
        hex_high = hex_to_int(nav[i]);
        hex_low = hex_to_int(nav[i + 1]);
        nav_t[j++] = (hex_high << 4) | hex_low;
    }
}

/* Input CSSR data from file */
extern int input_cssrf(rtcm_t *rtcm, gtime_t time, FILE *fp) {
    int week, ssr_time, prn, rev[2], ncssr=0, ssr_timep, fp_len, ret;
    char buff[1024], sys;
//    uint8_t msg_buff[1024];
    int has = 0, madoca = 0, b2b = 0;
    gtime_t ssr_time0={0};

    while (fgets(buff, sizeof(buff), fp)) {
        uint8_t msg_buff[1024];
        char navstr[1024];
        if (sscanf(buff, "%d %d %c%d %d %d %s",
                   &week, &ssr_time, &sys, &prn, &rev[0], &rev[1], navstr) < 7) {
            return -1;
        }
        if (ncssr!=0 && ssr_timep!=ssr_time) break;
        ssr_time0 = gpst2time(week, ssr_time);
//        /* Assume observation frequency does not higher than 2 Hz */
//        if (timediff(ssr_time0, time) < -0.6) {
//            /* observation faster than ssr data, read until observation time */
//            continue;
//        }
//        else if (timediff(ssr_time0, time) > 0.6) {
//            /* observation slower than ssr data */
//            break;
//        }
        ncssr++;
        rtcm->time = ssr_time0; /* Message receiving time */
        ssr_timep = ssr_time;
        fp_len = ftell(fp);

        str_hex(navstr, msg_buff);
        switch (sys) {
//            case 'E':   ret = decode_galrawE6b(rtcm, msg_buff); has     += 1;   break;
//            case 'J':   ret = decode_qzsrawL6e(rtcm, msg_buff); madoca  += 1;   break;
//            case 'C':   ret = decode_bdsrawB2b(rtcm, msg_buff); b2b     += 1;   break;
            default:    ret = 0;
        }

    }
    if (madoca) {

    }
    if (has) {
//        rtcm->cssr[1].week = week;
//        rtcm->cssr[1].tow0 = (int) (ssr_time / 3600) * 3600;
//        decoder_has(&rtcm->cssr[1]);
    }
    if (b2b) {

    }
    fseek(fp, fp_len, SEEK_SET);
//    fgets(buff, sizeof(buff), fp);
//    sscanf(buff, "%d %d %c%d %d %d %s",
//           &week, &ssr_time, &sys, &prn, &rev[0], &rev[1], navstr);
//    fclose(fp);
    return ncssr;
}