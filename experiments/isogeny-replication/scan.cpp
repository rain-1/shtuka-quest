// Vectorized version of canonical_branches in kappa_scan.py.
// Every intermediate inside red is an exact integer below 2^53.
// Using floor with division by p (no fast-math) gives the exact remainder.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>
#include <cstdint>
#include <omp.h>
using namespace std;
using I=int64_t;
I power(I a,I n,I mod){I r=1;while(n){if(n&1)r=r*a%mod;a=a*a%mod;n/=2;}return r;}
struct State { double prev=0,cur=1,one=0,at=0,x=0; };
int main(){
 vector<I>a,c; I aa,cc;while(cin>>aa>>cc){a.push_back(aa);c.push_back(cc);}
 vector<int> primes;
 for(int p=3;p<=10000;p+=2){bool ok=true;for(int q:primes){if(q*q>p)break;if(p%q==0){ok=false;break;}}if(ok)primes.push_back(p);}
 vector<vector<int8_t>> out(primes.size(),vector<int8_t>(a.size(),-1));
 #pragma omp parallel for schedule(dynamic)
 for(int ip=(int)primes.size()-1;ip>=0;ip--){
 int p=primes[ip],m=p/2;I mod=I(p)*p;vector<int> inv(p,1),idx(p,-1),v(a.size(),-1);
 for(int i=2;i<p;i++)inv[i]=p-I(p/i)*inv[p%i]%p;
 vector<double>x;
 for(int j=0;j<(int)a.size();j++){
 if(a[j]%p==0||c[j]%p==0||(c[j]-a[j])%p==0)continue;
 I t=c[j]%mod,u=inv[t%p];u=(u*(2-t*u)%mod+mod)%mod;
 v[j]=(a[j]%mod)*u%mod;int r=v[j]%p;
 if(idx[r]<0){idx[r]=x.size();x.push_back(r);}
 }
 int n=x.size();vector<double>prev(n),cur(n,1),one(n),at(n);
 // For any integer z in the loop, floor(z/p) equals floor(z*recip)
 // except potentially at exact multiples. The positive offset is far
 // smaller than 1/p and dominates the floating-point error.
 double recip=1./p;
 auto red=[&](double z){return z-p*floor(z*recip+1e-6);};
 for(int i=0;i<m;i++){
 double h=inv[2*i+1],g=inv[2*i+2],k=2*i+1;
 #pragma omp simd
 for(int j=0;j<n;j++){
 double t=red(cur[j]*h);one[j]=red(one[j]+t);at[j]=red((at[j]+t)*x[j]);
 double u=red(k*(1+x[j])*cur[j]-(k-1)*x[j]*prev[j]);prev[j]=cur[j];cur[j]=red(u*g);
 }}
 for(int j=0;j<(int)a.size();j++)if(v[j]>=0){
 int k=idx[v[j]%p],h=cur[k];if(!h)continue;
 I d=(4LL*(I(one[k])-I(at[k]))*inv[h]%p+p)%p;
 I phi=power(v[j],p,mod)*(1+p*d)%mod;out[ip][j]=(phi==v[j]);
 }}
 ofstream f("status.bin",ios::binary);for(auto &r:out)f.write((char*)r.data(),r.size());
}
