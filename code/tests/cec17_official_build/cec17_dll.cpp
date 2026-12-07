#include <windows.h>
#include <stdio.h>
#include <math.h>
#include <malloc.h>
double *OShift,*M,*y,*z,*x_bound;
int ini_flag=0,n_flag,func_flag,*SS;
#include "cec17_test_func_patched.cpp"
extern "C" __declspec(dllexport) void cec17(double *x, double *f, int nx, int mx, int func_num){ cec17_test_func(x,f,nx,mx,func_num); }
