//
// Created by User on 2024/4/24.
//
#include "rtklib.h"
#ifdef WIN32
#include <winsock2.h>
#include <windows.h>
#else
#include <pthread.h>
#include <sys/select.h>
#endif
#ifdef __cplusplus
extern "C" {
#endif

#define W_8
#ifdef W_8
typedef unsigned char unit;
#elif W_16
typedef unsigned short unit;
#endif

typedef struct {
    int *condensed_matrix;   /* The n*n dispersal matrix with rows deleted */
    int *row_identities;     /* A nx1 vector of the original row identities of the cond_matrix */
} Condensed_Matrix;

extern void gf_modar_setup();
extern int gf_single_multiply(int a, int b);
extern int gf_single_divide(int a, int b);
extern void gf_fprint_matrix(FILE *f, int *m, int rows, int cols);
extern void gf_fast_add_parity(void *to_add, void *to_modify, int size);
extern void gf_add_parity(void *to_add, void *to_modify, int size);
extern void gf_mult_region(void *region, int size, int factor);
extern int gf_log(int value);
extern int *gf_make_vandermonde(int rows, int cols);
extern int *gf_make_dispersal_matrix(int rows, int cols);
extern Condensed_Matrix *gf_condense_dispersal_matrix(
        int *disp,          /* The rows*cols dispersal matrix */
        int *existing_rows, /* A 0/1 column vector -- 1 if the row still exists */
        int rows,
        int  cols);
EXPORT int *gf_invert_matrix(int *mat, int rows);
EXPORT int *gf_matrix_multiply(int *a, int *b, int rows, int cols);  /* Must be square */
extern void gf_write_matrix(FILE *f, int *a, int rows, int cols);
extern int *gf_read_matrix(FILE *f, int *rows, int *cols);

#ifdef __cplusplus
}
#endif