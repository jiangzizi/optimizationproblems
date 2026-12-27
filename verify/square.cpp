// Exact Kronecker packing with 192-bit slots. Linux x86-64 GMP ABI.
#include <algorithm>
#include <iostream>
#include <fstream>
#include <vector>
#include <stdexcept>
#include <cstdint>
using u64=uint64_t;
using u128=__uint128_t;
extern "C" void __gmpn_sqr(u64*,const u64*,long);
extern "C" void __gmpn_mul_n(u64*,const u64*,const u64*,long);
std::string dec(u128 x){
    std::string out;
    do{out+=char('0'+x%10);x/=10;}while(x);
    std::reverse(out.begin(),out.end());return out;
}
int main(int argc,char** argv){
    if(argc!=4) throw std::runtime_error("square input.bin coefficients.u128 denominator-or-zero");
    const u64 D=std::stoull(argv[3]);
    std::ifstream in(argv[1],std::ios::binary|std::ios::ate);
    long len=in.tellg();
    if(len<=0||len%8||len>8L*(1<<25))throw std::runtime_error("input length");
    long n=len/8;
    std::vector<u64> a(n), A(3*n),B(3*n),C(6*n);
    in.seekg(0);in.read((char*)a.data(),len);
    if(!in)throw std::runtime_error("read");
    u128 mass=0;
    for(long i=0;i<n;i++){
        if(D && a[i]>D)throw std::runtime_error("range");
        A[3*i]=a[i];mass+=a[i];
        B[3*(n-1-i)]=D?D-a[i]:0;
    }
    if(!mass || (D && 2*mass!=u128(n)*D))throw std::runtime_error("invalid mass");
    // n < 2^26, factors < 2^64, so coefficients < 2^154.
    if(D) __gmpn_mul_n(C.data(),A.data(),B.data(),3*n);
    else __gmpn_sqr(C.data(),A.data(),3*n);
    std::vector<u128> c(2*n-1);
    u128 best=0,second=0;
    long peak=-1, ties=0;
    for(long k=0;k<2*n-1;k++){
        if(C[3*k+2])throw std::runtime_error("128-bit output overflow");
        u128 x=c[k]=(u128(C[3*k+1])<<64)+C[3*k];
        if(x>best){second=best;best=x;peak=k;ties=1;}
        else if(x==best)ties++;
        else second=std::max(second,x);
    }
    if(peak<0)throw std::runtime_error("no peak");
    u128 dot=0;
    for(long j=std::max(0L,peak-n+1);j<=std::min(peak,n-1);j++)
        dot+=u128(a[j])*(D?D-a[n-1-peak+j]:a[peak-j]);
    if(dot!=best)throw std::runtime_error("direct recomputation mismatch");
    std::ofstream out(argv[2],std::ios::binary);
    out.write((char*)c.data(),c.size()*16);
    out.close(); if(!out)throw std::runtime_error("write");
    std::cout<<n<<" "<<dec(mass)<<" "<<dec(best)<<" "<<peak-(D?n-1:0)<<" "<<ties<<" "<<dec(best-second)<<"\n";
}
