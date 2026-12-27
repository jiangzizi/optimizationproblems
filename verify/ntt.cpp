// Exact linear autoconvolution or signed overlap on unsigned integer heights.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
using u32=uint32_t;
using u64=uint64_t;
using u128=__uint128_t;
using Vec=std::vector<u32>;
using Heights=std::vector<u64>;
constexpr int K=6;
constexpr u32 P[K]={998244353,469762049,754974721,1224736769,2013265921,1811939329};
static_assert(__BYTE_ORDER__==__ORDER_LITTLE_ENDIAN__, "little-endian host required");
void check(bool ok, const char* why) { if(!ok) throw std::runtime_error(why); }

u32 power(u64 a,u32 n,u32 p){
    u64 x=1;
    while(n){ if(n&1)x=x*a%p; a=a*a%p; n>>=1; }
    return u32(x);
}
u32 root_for(u32 p,u32 n){
    check(p>2 && p<(1u<<31), "unsafe modulus");
    for(u32 d=2;u64(d)*d<=p;++d) check(p%d!=0,"composite modulus");
    check((p-1)%n==0,"unsupported length");
    for(u32 g=2;g<p;++g){
        u32 w=power(g,(p-1)/n,p);
        if(power(w,n/2,p)==p-1 && power(w,n,p)==1) return w;
    }
    throw std::runtime_error("no primitive root");
}

template<u32 p> struct Transform {
    const u32 n,w;
    Vec tw;
    Transform(u32 n,u32 w):n(n),w(w),tw(n/2){}
    static u32 mul(u32 x,u32 y){ return u64(x)*y%p; }
    static u32 plus(u32 x,u32 y){ u32 t=x+y; return t>=p?t-p:t; }
    static u32 minus(u32 x,u32 y){ return x>=y?x-y:x+p-y; }
    // DIF forward and DIT inverse have matching bit-reversed spectra.
    template<bool inverse> void transform(Vec& a){
        const u32 r=inverse?power(w,p-2,p):w;
        for(u32 m=inverse?1:n/2; m && m<n; m=inverse?m*2:m/2){
            const u32 step=power(r,n/(2*m),p);
            tw[0]=1;
            for(u32 j=1;j<m;++j)tw[j]=mul(tw[j-1],step);
            for(u32 start=0;start<n;start+=2*m){
                u32* lo=&a[start], *hi=lo+m;
                for(u32 j=0;j<m;++j){
                    const u32 x=lo[j], y=inverse?mul(tw[j],hi[j]):hi[j];
                    lo[j]=plus(x,y);
                    hi[j]=inverse?minus(x,y):mul(tw[j],minus(x,y));
                }
            }
        }
        if(inverse){
            const u32 inv=power(n,p-2,p);
            for(auto &v:a)v=mul(v,inv);
        }
    }
    Vec convolution(const Heights& x,u64 D){
        Vec a(n);
        for(size_t i=0;i<x.size();++i) a[i]=x[i]%p;
        transform<false>(a);
        if(D){
            Vec b(n);
            for(size_t i=0;i<x.size();++i)b[x.size()-1-i]=(D-x[i])%p;
            transform<false>(b);
            for(u32 i=0;i<n;++i)a[i]=mul(a[i],b[i]);
        }else for(auto& v:a)v=mul(v,v);
        transform<true>(a);
        return a;
    }
};

struct Wide {
    u64 x[3]={};
    // z <- z * m + a, all intermediate values < product(P).
    void madd(u32 m,u32 a){
        u128 t=a;
        for(auto& v:x){
            t+=u128(v)*m;
            v=u64(t); t>>=64;
        }
        check(t==0,"CRT overflow");
    }
    bool operator<(const Wide& b) const {
        for(int i=2;i>=0;--i) if(x[i]!=b.x[i]) return x[i]<b.x[i];
        return false;
    }
};
static_assert(sizeof(Wide)==24,"unexpected padding");

int main(int argc,char** argv) try{
    check(argc==5,"usage: ntt heights.u64 coefficients.bin D_or_0 width");
    std::ifstream in(argv[1],std::ios::binary|std::ios::ate);
    check(in.good(),"input open failed");
    const auto bytes=in.tellg();
    check(bytes>0 && bytes%8==0 && bytes<=8*(1<<22),"invalid uint64 input length");
    Heights x(size_t(bytes)/8);
    in.seekg(0);
    check(bool(in.read((char*)x.data(),bytes)),"input truncated");
    const u64 D=std::stoull(argv[3]);
    const int width=std::stoi(argv[4]);
    check(width==16 || width==24,"width must be 16 or 24");
    u128 S=0;
    for(u64 v:x){check(!D || v<=D,"box violation"); S+=v;}
    check(S && (!D || S*2==u128(D)*x.size()),"bad mass");
    const u32 length=2*x.size()-1;
    u32 n=2;
    while(n<length)n*=2;
    Wide product; product.x[0]=1;
    u32 w[K],inv[K][K]={};
    for(int j=0;j<K;++j){
        product.madd(P[j],0);
        w[j]=root_for(P[j],n);
        for(int i=0;i<j;++i){
            check(P[i]!=P[j],"duplicate modulus");
            inv[i][j]=power(P[i],P[j]-2,P[j]);
            check((u64(P[i])*inv[i][j])%P[j]==1,"bad inverse");
        }
    }
    // N<=2^22, heights and complements <2^64. Every coefficient is <N*2^128.
    check(product.x[2]>=x.size(),"insufficient CRT range");
    std::array<Vec,K> residues;
    #pragma omp parallel for num_threads(6)
    for(int j=0;j<K;++j){
        switch(j){
#define CASE(J) case J: residues[J]=Transform<P[J]>(n,w[J]).convolution(x,D); break;
            CASE(0) CASE(1) CASE(2) CASE(3) CASE(4) CASE(5)
#undef CASE
        }
    }
    for(int j=0;j<K;++j){
        u64 total=0;
        for(u32 i=0;i<length;++i) total+=residues[j][i];
        for(u32 i=length;i<n;++i) check(!residues[j][i],"nonzero padding");
        const u64 mass=S%P[j];
        check(total%P[j]==mass*mass%P[j],"mass mismatch");
    }
    std::vector<Wide> coeff(length);
    #pragma omp parallel for num_threads(6)
    for(u32 i=0;i<length;++i){
        u32 digits[K];
        for(int j=0;j<K;++j){
            const u32 p=P[j];
            u64 q=residues[j][i];
            for(int k=0;k<j;++k)
                q=((q+p-(digits[k]%p))*inv[k][j])%p;
            digits[j]=u32(q);
        }
        for(int k=K-1;k>=0;--k)coeff[i].madd(P[k],digits[k]);
    }
    const auto pos=std::max_element(coeff.begin(),coeff.end());
    check(!pos->x[2] || width==24,"use 24-byte slots");
    std::ofstream out(argv[2],std::ios::binary);
    check(out.good(),"output open failed");
    for(const auto& z:coeff) out.write((const char*)z.x,width);
    out.close();
    check(out.good(),"output write failed");
    std::cout<<"n="<<x.size()<<" length="<<length<<" ntt="<<n<<" first_peak_index="<<(pos-coeff.begin())<<"\n";
    return 0;
}catch(const std::exception& e){
    std::cerr<<"ERROR "<<e.what()<<"\n"; return 1;
}
