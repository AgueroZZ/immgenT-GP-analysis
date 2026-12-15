// Blocked coordinate updates for a fixed dictionary and point-exponential priors.
// R matrices are column-major. Cells are ordered by source feature mask.
// Each OpenMP tile handles independent cells, in the same GP order as flashier.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <cmath>
#include <algorithm>
#include <vector>
#include <omp.h>
using std::max;
constexpr int B=64;
static inline int nc(SEXP a){return Rf_ncols(a);}
static inline int nr(SEXP a){return Rf_nrows(a);}
static inline void posterior(double x, double s, double inv_scale, double log_as,
                             double lp, double ldiff, double& m, double& m2, double& kl) {
    const double z=x/s-s*inv_scale;
    double lmi,m1s,m2s;
    if(z >= -12.) {
        double lph=z>8.5 ? 0. : std::log(.5*std::erfc(-z*.7071067811865475244));
        lmi=.5*z*z+lph+.9189385332046727418;
        m1s=z+std::exp(-lmi);
        m2s=z*m1s+1.;
    } else {
        // Inverse Mills ratio and conditional moments in the far left tail.
        double t=1./z, q=t*t;
        double ser=1-q*(1-q*(3-q*(15-q*(105-945*q))));
        lmi=std::log(-t*ser);
        m1s=-t*(1-q*(2-q*(10-q*(74-706*q))));
        m2s=q*(2-q*(10-q*(74-706*q)));
    }
    const double odds=ldiff+log_as+lmi;
    double w, ll;
    if(!std::isfinite(lp)){w=1.;ll=log_as+lmi;}
    else{
        double e=std::exp(-std::abs(odds));
        w=(odds>=0?1.:e)/(1.+e);
        ll=lp+max(odds,0.)+std::log1p(e);
    }
    m=w*max(s*m1s,0.);
    m2=max(m*m,w*max(s*s*m2s,0.));
    kl=ll-(.5/(s*s))*(2*x*m-m2);
}
extern "C" SEXP masked_sweep(SEXP in, SEXP old, SEXP ext, SEXP rhs, SEXP grams,
                              SEXP groups, SEXP pis, SEXP scales, SEXP ub, SEXP bg,
                              SEXP by, SEXP nthread, SEXP full) {
    const int n=nr(in),k=nc(in),ng=Rf_length(groups)-1,threads=Rf_asInteger(nthread);
    const bool batch=Rf_length(ub)>0, detailed=Rf_asLogical(full);
    const double beta=Rf_asReal(ext);
    const int* starts=INTEGER(groups);
    const double *cur=REAL(in), *prev=REAL(old), *H=REAL(rhs), *G=REAL(grams);
    const double *u=REAL(ub), *Gv=REAL(bg), *Yv=REAL(by), *pi=REAL(pis), *scale=REAL(scales);
    SEXP res=PROTECT(Rf_allocVector(VECSXP,5));
    SET_VECTOR_ELT(res,0,Rf_allocMatrix(REALSXP,n,k));
    SET_VECTOR_ELT(res,1,Rf_allocVector(REALSXP,batch?n:0));
    SET_VECTOR_ELT(res,2,Rf_allocVector(REALSXP,1));
    SET_VECTOR_ELT(res,3,Rf_allocVector(REALSXP,1));
    SET_VECTOR_ELT(res,4,Rf_allocMatrix(REALSXP,detailed?n:0,k));
    double *L=REAL(VECTOR_ELT(res,0)), *bv=REAL(VECTOR_ELT(res,1)), *second=REAL(VECTOR_ELT(res,4));
    std::vector<int> row,grp;
    for(int b=0;b<ng;b++)for(int i=starts[b];i<starts[b+1];i+=B){row.push_back(i);grp.push_back(b);}
    const int tiles=row.size();
    std::vector<double> loss(tiles),kl(tiles);
    #pragma omp parallel for schedule(static) num_threads(threads)
    for(int h=0;h<tiles;h++) {
        const int b=grp[h], start=row[h], count=std::min(B,starts[b+1]-start);
        const double *g=G+b*k*k, *t=Gv+(batch?b*k:0);
        alignas(64) double a[B],c[B];
        double ll=0., ss=0.;
        for(int j=0;j<k;j++){
            int p=start+n*j;
            #pragma omp simd
            for(int i=0;i<count;i++)L[p+i]=cur[p+i]+beta*(cur[p+i]-prev[p+i]);
        }
        for(int j=0;j<k;j++){
            const double* gc=g+k*j;
            const double den=gc[j], s=1./std::sqrt(den), inv=1./scale[j];
            const double lp=std::log(pi[j]), ld=std::log1p(-pi[j])-lp, las=std::log(s*inv);
            int p=start+n*j;
            #pragma omp simd
            for(int i=0;i<count;i++){a[i]=-H[p+i];c[i]=0.;}
            // Lower triangle doubles as the mean cross term in E[weighted RSS].
            for(int l=0;l<j;l++){
                double z=gc[l]; const double *v=L+n*l+start;
                #pragma omp simd
                for(int i=0;i<count;i++)a[i]+=z*v[i];
            }
            for(int l=j+1;l<k;l++){
                double z=gc[l]; const double *v=L+n*l+start;
                #pragma omp simd
                for(int i=0;i<count;i++)c[i]+=z*v[i];
            }
            for(int i=0;i<count;i++){
                double x=-(a[i]+c[i]+(batch?u[start+i]*t[j]:0.))/den;
                double m,m2,kld;
                posterior(x,s,inv,las,lp,ld,m,m2,kld);
                L[p+i]=m; if(detailed)second[p+i]=m2;
                ss+=2.*m*a[i]+den*m2; ll+=kld;
            }
        }
        if(batch){
            for(int i=0;i<count;i++)a[i]=Yv[start+i];
            for(int j=0;j<k;j++){
                const double *v=L+n*j+start;double z=t[j];
                #pragma omp simd
                for(int i=0;i<count;i++)a[i]-=v[i]*z;
            }
            for(int i=0;i<count;i++)bv[start+i]=a[i];
        }
        loss[h]=ss;kl[h]=ll;
    }
    long double sl=0.,sk=0.;
    for(int h=0;h<tiles;h++){sl+=loss[h];sk+=kl[h];}
    REAL(VECTOR_ELT(res,2))[0]=sl;
    REAL(VECTOR_ELT(res,3))[0]=sk;
    UNPROTECT(1);
    return res;
}

// k x p dictionary, weighted right-hand vector r, p x ng measured indicators.
// Output is F' diag(r) applied to each file's indicator.
extern "C" SEXP mask_cross(SEXP mat,SEXP vec,SEXP obs,SEXP nt){
    int k=nr(mat),p=nc(mat),ng=nc(obs),threads=Rf_asInteger(nt);
    const double *F=REAL(mat), *r=REAL(vec);const int *M=INTEGER(obs);
    SEXP out=PROTECT(Rf_allocMatrix(REALSXP,k,ng)); double* A=REAL(out);
    #pragma omp parallel for collapse(2) schedule(static) num_threads(threads)
    for(int b=0;b<ng;b++)for(int start=0;start<k;start+=32){
        double z[32]={};int count=std::min(k-start,32);
        for(int q=0;q<p;q++)if(M[q+b*p]){
            double x=r[q];
            #pragma omp simd
            for(int l=0;l<count;l++)z[l]+=F[q*k+start+l]*x;
        }
        for(int l=0;l<count;l++)A[b*k+start+l]=z[l];
    }
    UNPROTECT(1);return out;
}
// Sparse dot products with a CSC matrix, one output per column.
extern "C" SEXP col_dot(SEXP p, SEXP i, SEXP x, SEXP y, SEXP nt){
    int cols=Rf_length(p)-1,threads=Rf_asInteger(nt);
    const int *ptr=INTEGER(p), *idx=INTEGER(i);
    const double* val=REAL(x),*v=REAL(y);
    SEXP out=PROTECT(Rf_allocVector(REALSXP,cols));double* z=REAL(out);
    #pragma omp parallel for schedule(static) num_threads(threads)
    for(int col=0;col<cols;col++){
        double a=0.;for(int r=ptr[col];r<ptr[col+1];r++)a+=val[r]*v[idx[r]];z[col]=a;
    }
    UNPROTECT(1);return out;
}
// Compute sufficient statistics for the shared batch gene vector. Sum L'u
// across only the groups which report the gene in question.
extern "C" SEXP gene_rhs(SEXP mat, SEXP in, SEXP obs, SEXP group, SEXP ub, SEXP by, SEXP nt){
    int k=nr(mat),p=nc(mat),n=nr(in),ng=nc(obs),threads=Rf_asInteger(nt);
    const int *M=INTEGER(obs), *starts=INTEGER(group);
    const double *F=REAL(mat), *L=REAL(in), *u=REAL(ub), *y=REAL(by);
    SEXP out=PROTECT(Rf_allocVector(REALSXP,p));double* x=REAL(out);
    std::vector<double> Z(ng*k);
    #pragma omp parallel for schedule(static) num_threads(threads)
    for(int j=0;j<k;j++)for(int b=0;b<ng;b++){
        double z=0.;
        #pragma omp simd reduction(+:z)
        for(int i=starts[b];i<starts[b+1];i++)z+=L[j*n+i]*u[i];
        Z[b*k+j]=z;
    }
    #pragma omp parallel for schedule(static) num_threads(threads)
    for(int q=0;q<p;q++){
        double z=0.;
        for(int b=0;b<ng;b++)if(M[b*p+q]){
            #pragma omp simd reduction(+:z)
            for(int j=0;j<k;j++)z+=F[q*k+j]*Z[b*k+j];
        }
        x[q]=y[q]-z;
    }
    UNPROTECT(1);return out;
}
