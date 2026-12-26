// Weighted QR by exact line search along the edges at a four-row basis.
// Failed solves are passed back to a general dual linear program.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
#include <numeric>
using Row = std::array<double,4>;
using Basis = std::array<int,4>;
double dot(const Row& a,const Row& b) {
    return std::inner_product(a.begin(),a.end(),b.begin(),0.0);
}
bool inverse_columns(const Row* x,const Basis& base,Row* cols) {
    double a[4][8]={};
    for(int i=0;i<4;i++) {
        for(int j=0;j<4;j++) a[i][j]=x[base[i]][j];
        a[i][4+i]=1;
    }
    for(int i=0;i<4;i++) {
        int pivot=i;
        for(int j=i+1;j<4;j++)
            if(std::abs(a[j][i])>std::abs(a[pivot][i])) pivot=j;
        if(std::abs(a[pivot][i])<1e-11) return false;
        if(pivot!=i) std::swap(a[i],a[pivot]);
        double div=a[i][i];
        for(double &v:a[i]) v/=div;
        for(int j=0;j<4;j++) if(j!=i) {
            double mult=a[j][i];
            for(int k=0;k<8;k++) a[j][k]-=mult*a[i][k];
        }
    }
    for(int i=0;i<4;i++) for(int j=0;j<4;j++) cols[i][j]=a[j][4+i];
    return true;
}
struct Knot {double step,jump;int id;};
bool fit(int n,const Row* x,const double* y,const double* w,double tau,Basis& base,Row& beta) {
    std::vector<Knot> knots;
    knots.reserve(n);
    std::vector<double> residual(n);
    for(int iter=0;iter<80;iter++) {
        Row directions[4],gradient{};
        if(!inverse_columns(x,base,directions)) return false;
        beta.fill(0);
        for(int j=0;j<4;j++) for(int k=0;k<4;k++)
            beta[k]+=directions[j][k]*y[base[j]];
        for(int i=0;i<n;i++) {
            residual[i]=y[i]-dot(x[i],beta);
            if(std::find(base.begin(),base.end(),i)!=base.end()) continue;
            double g=w[i]*((residual[i]<0)-tau);
            for(int k=0;k<4;k++) gradient[k]+=g*x[i][k];
        }
        double best=-1e-8;
        int leave=-1,sign=0;
        for(int j=0;j<4;j++) {
            double g=dot(gradient,directions[j]);
            for(int s:{-1,1}) {
                double slope=s*g+w[base[j]]*(s<0 ? tau:1-tau);
                if(slope<best){leave=j;sign=s;best=slope;}
            }
        }
        if(leave<0) return true;
        knots.clear();
        for(int i=0;i<n;i++) {
            if(std::find(base.begin(),base.end(),i)!=base.end()) continue;
            double speed=sign*dot(x[i],directions[leave]);
            if(speed*residual[i]>0)
                knots.push_back({residual[i]/speed, w[i]*std::abs(speed),i});
        }
        std::sort(knots.begin(),knots.end(),[](auto& a,auto& b){return a.step<b.step;});
        int enter=-1;
        for(auto& k:knots) {
            best+=k.jump;
            if(best>=-1e-10){enter=k.id;break;}
        }
        if(enter<0) return false;
        base[leave]=enter;
    }
    return false;
}
extern "C" void grid(int n,int H,int K,const Row* x,const double* yt,const double* weights,
                     const double* taus,Basis* bases,Row* beta,int* failed) {
    for(int h=0;h<H;h++) for(int k=0;k<K;k++) {
        int p=h*K+k;
        Basis b=bases[p];
        if(*std::min_element(b.begin(),b.end())<0)
            b=h>0?bases[p-K]:Basis{0,n/3,2*n/3,n-1};
        bool ok=fit(n,x,yt+h*n,weights,taus[k],b,beta[p]);
        if(ok) bases[p]=b;
        else bases[p]={0,n/3,2*n/3,n-1};
        failed[p]=!ok;
    }
}
