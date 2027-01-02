// Higher precision fallback for high cancellation on zero-source bit records.
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <vector>
using R=boost::multiprecision::number<boost::multiprecision::cpp_bin_float<192,boost::multiprecision::digit_base_2>>;
constexpr int N=44;
struct Mat{ R a[N][N]; };
struct Val{R s,a;};
Val walk(int n, const Mat* src, Mat* scratch){
    if (!n) return {R(1),R(1)};
    const auto& M=src->a;
    int k=n-2, j=n-1;
    R det=M[k][k]*M[j][j]-M[j][k]*M[j][k];
    R gain=1/sqrt(det);
    R aa=M[j][j]/det,ab=-M[j][k]/det,bb=M[k][k]/det;
    for (int i=0;i<k;i++){
        R x=M[k][i]*aa+M[j][i]*ab, y=M[k][i]*ab+M[j][i]*bb;
        for (int l=0;l<=i;l++) scratch->a[i][l]=M[i][l]-x*M[k][l]-y*M[j][l];
    }
    auto v=walk(k,scratch,scratch+1);
    auto u=walk(k,src,scratch+1);
    return {gain*v.s-u.s,gain*v.a+u.a};
}
extern "C" int eval_hi(int n, const double *K, double *out){
    if(n%2 || n<0 || n>N) return -1;
    std::vector<Mat> buf(1+n/2);
    for(int i=0;i<n;i++)for(int j=0;j<=i;j++)buf[0].a[i][j]=K[i*n+j];
    auto val=walk(n,&buf[0],&buf[0]+1);
    out[0]=double(val.s); out[1]=double(val.a);
    return 0;
}
