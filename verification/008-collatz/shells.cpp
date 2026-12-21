// Exact shortcut Collatz comparisons. Compile with GCC, C++17 and GMP and GMPXX.
#include <algorithm>
#include <gmpxx.h>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <type_traits>
#include <string>
#include <vector>
using cpp_int=mpz_class;
using u64 = std::uint64_t;
constexpr int cap=2048;
struct Histogram{
    int last=0; u64 witness=0; std::vector<u64> freq;
    Histogram():freq(cap+1,0){}
    void add(int j,u64 n){++freq.at(j); if(j>last){last=j;witness=n;}}
    u64 count(int j) const {u64 r=0;for(int i=j+1;i<=last;++i)r+=freq[i];return r;}
};
// first failing prefix, so that the count at k equals the number of failures after k
template<class Int> void run(u64 n,u64 X,const std::vector<int>& loose,
                             const std::vector<int>& strict,Histogram& A,Histogram& B,Histogram& D){
    Int y=n;
    int a=0,b=0,s=0;
    for(int j=1;j<=cap;++j){
        if constexpr(std::is_same_v<Int,u64>){
            if(y>(UINT64_MAX-1)/3){
                run<cpp_int>(n,X,loose,strict,A,B,D);
                return;
            }
        }
        if((y&1)!=0){++s;y=3*y+1;}
        y>>=1;
        if(!a && s<strict[j]) a=j;
        if(!b && y<X)b=j;
        if(s<loose[j]){
            if(!a||!b||a>b) throw std::logic_error("inclusion failed");
            A.add(a,n); B.add(b,n); D.add(j,n);
            return;
        }
    }
    throw std::range_error("increase cap");
}
int main(int argc,char**argv){
    int maxm=argc==2?std::stoi(argv[1]):24;
    if(maxm<1||maxm>35)throw std::range_error("m must be 1 to 35");
    std::ofstream out("depths.csv");
    out<<"m,k,coefficient,shell,relaxed\n";
    std::cout<<"m,X,rank_at_m_plus_1,coefficient_zero,coefficient_witness,shell_zero,shell_witness,relaxed_zero,relaxed_witness\n";
    for(int m=1;m<=maxm;++m){
        const u64 X=u64(1)<<m;
        std::vector<int> loose(cap+1),strict(cap+1);
        cpp_int u=1,v=1,w=1,r=1;
        int al=0,as=0;
        for(int j=1;j<=cap;++j){
            // u/v=(3+1/X)^al / 2^(j-1), w/r=3^as / 2^j
            if(j!=1)v<<=1;
            r<<=1;
            while(u<v){u*=3*X+1;v*=X;++al;}
            while(w<r){w*=3;++as;}
            loose[j]=al; strict[j]=as;
        }
        Histogram A,B,D;
        for(u64 n=X;n<2*X;++n)run<u64>(n,X,loose,strict,A,B,D);
        std::cout<<m<<','<<X<<','<<D.count(m+1)<<','<<A.last<<','<<A.witness<<','
                 <<B.last<<','<<B.witness<<','<<D.last<<','<<D.witness<<std::endl;
        for(int j=0;j<=D.last;++j)out<<m<<','<<j<<','<<A.count(j)<<','<<B.count(j)<<','<<D.count(j)<<'\n';
    }
}
