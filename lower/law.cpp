// Piecewise phase areas for the period-two model. C++17, no dependencies.
// Build: c++ -O3 -std=c++17 law.cpp -o law
// Usage: ./law 338 248 full > pieces.tsv   (or use "ends" for the 53 end stages)
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>
using namespace std;
using R=long double;
using V=vector<R>;
constexpr R tol=1e-12L;
R cube(R x){return x*x*x;}
struct Lin{
 R a=0,b=0;
 R operator()(R t)const{return a+b*t;}
 Lin operator-(Lin z)const{return {a-z.a,b-z.b};}
 Lin operator+(Lin z)const{return {a+z.a,b+z.b};}
 Lin operator*(R c)const{return {a*c,b*c};}
};
struct Poly{
 R a=0,b=0,c=0;
 R operator()(R t)const{return a+t*(b+t*c);}
 Poly operator*(R v)const{return {a*v,b*v,c*v};}
 Poly& operator+=(Poly p){a+=p.a;b+=p.b;c+=p.c;return *this;}
};
Poly mul(Lin x,Lin y){return {x.a*y.a,x.a*y.b+x.b*y.a,x.b*y.b};}
struct Point{R t,y;};
using Polygon=vector<Point>;
// Clip by a+b*t+c*y >=0
Polygon clip(const Polygon& v,R a,R b,R c){
 Polygon out;
 if(v.empty())return out;
 out.reserve(v.size()+2);
 Point p=v.back();R x=a+b*p.t+c*p.y;
 for(auto q:v){
   R u=a+b*q.t+c*q.y;
   if((x<0)!=(u<0)){
     R w=x/(x-u);
     out.push_back({p.t+w*(q.t-p.t),p.y+w*(q.y-p.y)});
   }
   if(u>=0)out.push_back(q);
   p=q;x=u;
 }
 return out;
}
struct Strip{int q,s;Lin l,h;};
struct Change{R t;Poly p;};
struct Piece{R l,h;Poly p;};
// Green's formula on the phase rectangle, followed by a second
// integration along vertical fibres of polygons in (t,y).
struct Area{
 vector<Strip> d;
 int X,Y=1;
 vector<Change> events;
 void rec(int k,int j,Lin x,R slope,R scale,const Polygon& v){
   if(v.size()<3)return;
   if(k==(int)d.size()){
      Point p=v.back();
      for(Point z:v){
         R dt=z.t-p.t;
         if(fabsl(dt)>tol){
            R b=(z.y-p.y)/dt; Lin y{p.y-b*p.t,b};
            // A CCW polygon has negative dt at the upper y endpoint.
            Poly w=mul(y,x+y*(slope*.5L))*(-scale);
            events.push_back({p.t,w});events.push_back({z.t,w*(-1)});
         }
         p=z;
      }
      return;
   }
   if(k==j){rec(k+1,j,x,slope,scale,v);return;}
   auto &s=d[k];
   R c=s.q-d[j].q;
   R l=1e99L,h=-1e99L;
   for(auto p:v){R u=x(p.t)+c*p.y;l=min(l,u-s.h(p.t));h=max(h,u-s.l(p.t));}
   int n0=k?int(floorl(l/s.s))+1:0, n1=k?int(ceill(h/s.s))-1:0;
   for(int n=n0;n<=n1;++n){
      auto w=clip(v,x.a-s.l.a-n*s.s,x.b-s.l.b,c);
      if(w.size()>=3)rec(k+1,j,x,slope,scale,clip(w,s.h.a+n*s.s-x.a,s.h.b-x.b,-c));
   }
 }
 vector<Piece> solve(){
   if(d.size()<=2){
      Lin u=d[0].h-d[0].l;
      Lin v=d.size()==1?Lin{1,0}:(d[1].h-d[1].l)*(1.L/d[1].s);
      return {{0,1,mul(u,v)*(1.L/d[0].s)}};
   }
   // First choose a maximum-step reference row, then the tightest strips.
   sort(d.begin(),d.end(),[](Strip a,Strip b){return (a.h-a.l)(.5L)/a.s<(b.h-b.l)(.5L)/b.s;});
   auto best=max_element(d.begin(),d.end(),[](Strip a,Strip b){return a.s<b.s;});
   rotate(d.begin(),best,best+1);
   X=d[0].s;
   for(auto s:d)Y=lcm(Y,s.s/gcd(s.s,abs(s.q-d[0].q)));
   Polygon rect={{0,0},{1,0},{1,R(Y)},{0,R(Y)}};
   for(int j=0;j<(int)d.size();j++){
     auto &e=d[j];int r=e.q-d[0].q;
     for(int sign:{1,-1}){
        Lin z=sign==1?e.h:e.l;
        if(!j && z.a==0 && z.b==0)continue;
        int start=j?int(floorl((min(0,r*Y)-max(z(0),z(1)))/e.s))+1:0;
        int stop=j?int(ceill((X+max(0,r*Y)-min(z(0),z(1)))/e.s))-1:0;
        for(int n=start;n<=stop;n++)rec(0,j,{z.a+n*e.s,z.b},-r,R(sign)/(X*Y),rect);
     }
   }
   sort(events.begin(),events.end(),[](auto &a,auto &b){return a.t<b.t;});
   vector<Piece> out;Poly p;
   for(size_t k=0;k<events.size();){
     R t=events[k].t;
     while(k<events.size() && events[k].t<t+tol)p+=events[k++].p;
     if(k==events.size())break;
     R u=events[k].t;
     if(u<=t+tol)continue;
     R m=p((t+u)/2);
     if(m< -1e-11L || m>1+1e-11L){cerr<<setprecision(20)<<"area error "<<m<<" "<<t<<" "<<u<<" poly "<<p.a<<" "<<p.b<<" "<<p.c<<endl; for(auto s:d)cerr<<s.q<<" "<<s.s<<" "<<s.l.a<<" "<<s.l.b<<" "<<s.h.a<<" "<<s.h.b<<endl;abort();}
     if(m<2e-16L && max(abs(p(t)),abs(p(u)))<2e-16L)continue;
     if(!out.empty()){
       auto &z=out.back();
       if(abs(z.h-t)<1e-15L && abs(p.a-z.p.a)+abs(p.b-z.p.b)+abs(p.c-z.p.c)<2e-15L){
          z.h=u;continue;
       }
     }
     out.push_back({t,u,p});
   }
   return out;
 }
};
struct State{array<int,4> s;int extra;bool operator<(const State& a)const{return tie(s,extra)<tie(a.s,a.extra);}};
map<State,int> assignments(int m,string w){
 map<State,int> ans;
 int u=m%4,v=1,r=(2*m+1)%4,z=2;
 do{
   for(int nu:{1,3}){
    auto step=[&](int p,int q){
       int a=(nu*(p*u+q*r)*(p*v+q*z)%4+4)%4;
       return (a%2?w[(a+1)/2]-'0':2);
    };
    State st;for(int i=0;i<4;i++)st.s[i]=step(1,i);
    st.extra=step(3,-1);
    ans[st]++;
   }
   u=(u+m*r)%4;v=(v+m*z)%4;r=(r+2*u)%4;z=(z+2*v)%4;
 }while(!(u==m%4 && v==1 && r==(2*m+1)%4 && z==2));
 return ans;
}
struct Row{int q;R h,c;int s;};
struct Bound{int q,s,k;R c;};
int main(int argc,char**argv){
 assert(argc==4);int m=stoi(argv[1]); string w=argv[2];assert(m>=84);
 assert(set<string>({"214","224","241","242","244","248"}).count(w));
 const bool full=string(argv[3])=="full"; assert(full || string(argv[3])=="ends");
 R D=R(m)*(m+2),L=1+sqrtl(D)/m;
 auto H=[&](int q){return 1+L*q;};
 auto Y=[&](int q){R a=m+2.L*q*(m-q);return a*a/(16*D);};

 auto states=assignments(m,w);int total=0;
 for(auto &a:states)total+=a.second;
 cout<<setprecision(20);
 // Output column times are increasing. W is the winning weight.
 // Probability at time t=t0+z*(t1-t0) equals a + b*z + c*z*z after state weighting.
 cout<<"i\tq\tj\tW\tt0\tt1\ta\tb\tc\n";
 for(int it=0;it<(full?m:53);++it){
   const int i=full || it<27?it:m+it-53;
   R h=H(i),Z=H(i+1),A=cube(h),B=cube(Z),ci=A/Y(i);
   if(ci>=B)continue;
   for(auto &[st,n]:states){
     vector<Row> rows;
     for(int q=i;q>=0;--q){
       R f=H(q),c=cube(f)/Y(q);int s=st.s[q%4];
       R gap=max(A,ci)*(f/c-h/ci);
       if(gap>=9*f+1e-11L)break;
       if(gap<(s+1)*f+1e-11L)rows.push_back({q,f,c,s});
     }
     if(!i && st.extra==8){
        R f=3-L, a=3*m+2/L;
        rows.push_back({-1,f,16*D*f/(a*a),8});
     }
     for(auto row:rows){
       int q=row.q;
       for(int j=max(1,int(floorl(A/row.c))-row.s-1);j<=int(ceill(min(B/row.c,B*h/ci/row.h)));++j){
         R W=row.h*j,lo=max(A,j*row.c),hi=min({B,(j+row.s+1)*row.c,64*cube(W)});
         if(hi<=lo)continue;
         vector<Bound> cands;
         for(auto r:rows)if(r.q!=q){
            int k=ceill(W/r.h);
            lo=max(lo,k*r.c);
            if(lo>=hi)break;
            if((k+r.s)*r.c>lo)cands.push_back({r.q,r.s,k,r.c});
         }
         if(hi<=lo*(1+1e-17L))continue;
         V cuts{lo,hi};
         auto cut=[&](R t){if(t>lo && t<hi)cuts.push_back(t);};
         cut((j+1)*row.c);cut((j+row.s)*row.c);
         for(auto e:cands)cut((e.k+e.s)*e.c);
         sort(cuts.begin(),cuts.end());
         for(size_t k=1;k<cuts.size();k++){
           R l=cuts[k-1],u=cuts[k],dt=u-l,mid=(l+u)*.5L;
           if(dt<1e-17L*l)continue;
           Area area;
           Lin b{l/row.c-j,dt/row.c};
           area.d.push_back({q,row.s,b(.5L)>1?Lin{b.a-1,b.b}:Lin{},b(.5L)>row.s?Lin{R(row.s),0}:b});
           for(auto e:cands)if(mid<(e.k+e.s)*e.c)
              area.d.push_back({e.q,e.s,{},Lin{l/e.c-e.k,dt/e.c}});
           for(auto piece:area.solve()){
             auto [x,y,p]=piece;
             R l0=l+x*dt,u0=l+y*dt;
             if(u0-l0<=1e-17L*l0)continue;
             R weight=R(n)/total;
             cout<<i<<'\t'<<q<<'\t'<<j<<'\t'<<W<<'\t'<<l0<<'\t'<<u0<<'\t'
                 <<weight*p(x)<<'\t'<<weight*(y-x)*(p.b+2*x*p.c)<<'\t'<<weight*(y-x)*(y-x)*p.c<<'\n';
           }
         }
       }
     }
   }
 }
}
