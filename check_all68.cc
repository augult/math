// Math Magic 29. Proposed exclusion for all R>=34/5; see UPPER_680.md.
// The geometric argument and coverage map are in UPPER_680.md.
// C++17; no fast-math. An assertion or nonzero exit is not a certificate.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <stdexcept>
#ifdef __FAST_MATH__
#error Fast math is unsupported
#endif
#ifdef NDEBUG
#error Run with assertions
#endif
using namespace std;
using Z=int64_t; using W=__int128_t;
constexpr int D=384, turn=360*D, halfturn=turn/2, right=turn/4, never=4*turn;
constexpr Z M=1000000, T=1000000000;
constexpr int P=63,B=53,F=43,H=33,K=23;
int mod(int x){ x%=turn;return x<0?x+turn:x; }
Z ceildiv(W a,Z b){assert(a>=0&&b>0);return Z((a+b-1)/b);}
Z down(W a,Z b){return a>=0?Z(a/b):-ceildiv(-a,b);}
Z up(W a,Z b){return -down(-a,b);}
Z sint[turn];
Z sn(int x){return sint[mod(x)];}
Z cs(int x){return sn(x+right);}
struct Range{
 int l,r;
 int mid()const{return l+(r-l)/2;}
 int size()const{return r-l;}
 int hw()const{return r-mid();}
 bool empty()const{return r<l;}
 Range left()const{return {l,mid()};}
 Range last()const{return {mid(),r};}
};
// Scale each configuration by 43/(2R-5). As tau=43/(10R-25) varies
// over (0,1], a length tagged t becomes 43+(t-43)*tau. Both
// parameter endpoints and edge lengths are stored in millionths.
Range tau;
Z edge(int t,int i){return F*M+(t-F)*Z(i?tau.r:tau.l);}
void make_trig(){
 // Each direction is enclosed by an interval rotation by one tick, with
 // rational error bounds for sin and cos of that one tiny angle.
 constexpr Z Q=100000000000000000LL;
 Z dl=314159265358979323LL/halfturn, du=dl+1;
 Z sl=dl-ceildiv(W(ceildiv(W(du)*du,Q))*du,6*Q), su=du;
 Z cl=Q-ceildiv(W(du)*du,2*Q);
 Z cu=Q-Z((W(dl)*dl)/(2*Q))+1; // Q delta^4/24 < 1
 assert(W(du)*du<=300000000LL*W(Q)); // delta^2 <= 3e-9
 // Tighten sin upper bound: missing fifth order is < 1/Q.
 su=du-Z(W(Z(W(dl)*dl/Q))*dl/(6*Q))+1;
 Z x=Q,X=Q,y=0,Y=0;
 for(int i=0;i<=right;++i){
   assert(x<=X&&y<=Y&&y>=0&&x>=-Q/1000);
   Z q=(y+Y+Q/T)/(2*(Q/T));
   assert((q-1)*(Q/T)<=y&&Y<=(q+1)*(Q/T));
   sint[i]=sint[halfturn-i]=q;
   if(i==right)break;
   assert(x>=0);
   Z a=down(W(x)*cl-W(Y)*su,Q),b=up(W(X)*cu-W(y)*sl,Q);
   Z c=down(W(x)*sl+W(y)*cl,Q),d=up(W(X)*su+W(Y)*cu,Q);
   x=a;X=b;y=c;Y=d;
 }
 for(int i=0;i<halfturn;i++)sint[halfturn+i]=-sint[i];
 assert(cs(0)==T&&sn(0)==0);
}
template<class Pred> int first(int l,int r,Pred pred){
 // return first satisfying integer (r+1 if none)
 while(l<=r){int a=l+(r-l)/2;if(pred(a))r=a-1;else l=a+1;}
 return l;
}
struct Geometry{
 int mu,sep;
 int shade[turn+1],invert[turn+1];
 int lower(int g)const{return shade[clamp(g,0,turn)];}
 int need(int a)const{return a<0?never:invert[min(a,turn)];}
 void setup(int t){
   // tau/edge increases with tau. The upper endpoint gives the
   // weakest lower bounds on both elementary angles and the shade.
   Z a=edge(t,1),q=tau.r,b=a+10*q;
   mu=first(0,right,[=](int x){return W(cs(x)-1)*2*a*b<=(W(a)*b+75*W(q)*q)*T;})-1;
   sep=2*(first(0,right,[=](int x){return (sn(x)+1)*2*a>=(a-5*q)*T;})-1);
   for(int g=0;g<=turn;g++){
     int r=(g+1)/2;
     int phi=r>=right?right:first(0,right,[=](int y){return (sn(y)-1)*a>=(sn(r)+1)*b;});
     shade[g]=max(mu,halfturn-r-min(right,phi));
     assert(!g||shade[g]<=shade[g-1]);
   }
   for(int a=0;a<=turn;a++){
     int g=first(0,turn,[=](int x){return shade[x]<=a;});
     invert[a]=g>turn?never:max(g-1,0);
   }
 }
} geo[5];
const auto &p=geo[0],&d=geo[1],&f=geo[2],&h=geo[3],&k=geo[4];
// Coordinates of the piecewise-linear knots in hundredths of a degree.
struct Node{int x,y;};
constexpr Node lean_table[]={
 {-9000,4855},{-4400,4855},{-3800,5055},{-3000,5373},{-2400,5579},
 {-1800,5758},{-1400,5985},{-800,6305},{-200,6900},{0,7114},{800,7836},
 {1400,8458},{2000,9067},{2300,9280},{3300,10310},{4000,10890},
 {4900,11500},{5400,12000},{5600,12240},{5800,12700},{6800,13900},{7000,14100}};
constexpr Node cap_table[]={
 {6500,2877},{6800,3062},{7400,3424},{8000,3817},{8600,4240},
 {9200,4690},{9800,5159},{10400,5647},{11000,6152},{11600,6673},{12200,7207}};
template<size_t N> Range enclosure(const Node (&a)[N],int x){
 size_t i=0;
 while(i<N&&x*100>a[i].x*D)i++;
 if(i==0||i==N){int y=D*a[min(i,N-1)].y;return {y/100,(y+99)/100};}
 int w=a[i].x-a[i-1].x,u=100*x-a[i-1].x*D;
 Z val=Z(w*D-u)*a[i-1].y+Z(u)*a[i].y;
 return {int(val/(w*100)),int(ceildiv(val,w*100))};
}
int cap[turn+1],req[turn+1]; Range pot[turn+1];
int floorP(int x){return pot[clamp(halfturn+x,0,turn)].l;}
int ceilP(int x){return pot[clamp(halfturn+x,0,turn)].r;}
int needC(int z){return z>turn?never:req[max(0,z)];}
void constants(){
 make_trig();
 for(int i=0;i<5;i++)geo[i].setup(P-i*10);
 // Check that the secondary forbidden-arc endpoint is below the
 // minimum parent-child angle at the worst endpoint tau=1.
 for(int i=1;i<5;i++){int t=P-10*i;assert(t*(t+10)+75<2*t*t);}
 for(int i=0;i<=turn;i++){
   cap[i]=min(enclosure(cap_table,i).l+D/8,halfturn-h.sep-h.lower(i));
   pot[i]=enclosure(lean_table,i-halfturn);
   assert(!i||(cap[i-1]<=cap[i]&&pot[i-1].l<=pot[i].l&&pot[i-1].r<=pot[i].r));
 }
 assert(cap[f.sep]>0);
 for(int z=0;z<=turn;z++){
   int a=first(f.sep,turn,[&](int i){return cap[i]>=z;});
   req[z]=a>turn?never:max(f.sep,a-1);
 }
}
struct Vec{
 Z x,y;
 Z sq()const{return x*x+y*y;}
 Vec operator+(Vec b)const{return {x+b.x,y+b.y};}
 Vec operator-(Vec b)const{return {x-b.x,y-b.y};}
};
Vec ray(int t,int a,int i){Z m=edge(abs(t),i)*(t>0?1:-1);return {cs(a)*m/T,sn(a)*m/T};}
Z rotate_bound(Z length,int angle){
 if(angle>=halfturn)return 2*length;
 return ceildiv(W(2)*length*(sn((angle+1)/2)+1),T);
}
struct End{
 Vec loc; Z err;
};
struct Ball{
 End e[2];int depth;
 bool ok(int level,bool allow_same=false)const{
   // For fixed angles, distance minus required length is convex in
   // tau. Only two strict endpoint failures can exclude this pair.
   int t=68-5*(depth+level);
   for(int a:{0,1}){
     Z r=edge(t,a)-e[a].err;
     if(r<=0||e[a].loc.sq()>=r*r)return true;
   }
   if(!allow_same)return false;
   // A coincidence lies on the segment between endpoint relative centers.
   auto q=e[0],r=e[1];
   if(q.loc.x>q.err&&r.loc.x>r.err)return false;
   if(q.loc.x<-q.err&&r.loc.x<-r.err)return false;
   if(q.loc.y>q.err&&r.loc.y>r.err)return false;
   if(q.loc.y<-q.err&&r.loc.y<-r.err)return false;
   return true;
 }
};
struct Arcs{
 Range intervals[36]; int count=1;
 explicit Arcs(const Geometry& z){intervals[0]={z.mu,turn-z.mu};}
 void cut(int a,int b){
   // Remove an open arc; preserve equality, even singleton directions.
   for(int i=count-1;i>=0;i--){
      Range q=intervals[i];
      if(q.r<=a||q.l>=b)continue;
      if(q.l>=a&&q.r<=b&&q.l!=a&&q.r!=b){
        for(int j=i;j+1<count;j++)intervals[j]=intervals[j+1];
        count--;
      }else if(q.l>=a&&q.l!=a)intervals[i].l=b;
      else if(q.r<=b&&q.r!=b)intervals[i].r=a;
      else{
        assert(count<36);
        for(int j=count;j>i+1;j--)intervals[j]=intervals[j-1];
        count++; intervals[i].r=a;intervals[i+1]={b,q.r};
      }
   }
 }
 void trim(int a,int b){
    cut(-1,a);cut(b,turn+1);
 }
 struct Cone{int pole,width;};
 Cone cone(Vec v,Z r,Z r0){
   if(r<=0)return {0,0};
   Z n=v.sq(),a=n+r0*r0-r*r;
   if((r+r0)*(r+r0)<=n)return {0,0};
   if(r>r0&&n<(r-r0)*(r-r0))return {0,turn};
   if(!n)return {0,0};
   double C=double(a)/(2.*r0*sqrt(double(n)));
   if(C>=1)return {0,0};
   double ticks=halfturn/acos(-1.);
   int pole=int(round(atan2(double(v.y),double(v.x))*ticks));
   int b=min(right-1,int(ticks*acos(max(C,0.)))-1);
   if(b<=0)return {0,0};
   auto proved=[&](int x){
     Z dot=v.x*cs(x)+v.y*sn(x)-abs(v.x)-abs(v.y);
     return dot>=0&&W(2)*r0*dot>W(a)*T;
   };
   return {pole,proved(pole-b)&&proved(pole+b)?b:0};
 }
 void exclude(const Ball &q,int level,int t,const End *origin=nullptr,int angle=0){
   auto at=[&](int j){
     End a=q.e[j];
     if(origin){a.loc=a.loc-origin[j].loc;a.err+=origin[j].err;}
     return cone(a.loc,edge(68-5*(q.depth+level),j)-a.err,edge(t,j));
   };
   // Intersect forbidden cones for this SAME obstacle. Overlaps
   // involving different obstacles at the two ends are not combined.
   Cone l=at(1);
   if(!l.width)return;
   Cone u=at(0);
   if(!u.width)return;
   if(l.width==turn&&u.width==turn){count=0;return;}
   int du=mod(u.pole-l.pole+halfturn)-halfturn;
   int x=max(-l.width,du-u.width),y=min(l.width,du+u.width);
   if(y<=x)return;
   int a=mod(l.pole+x-angle);
   cut(a,a+y-x);
   if(a+y-x>turn)cut(a-turn,a+y-x-turn);
 }
 int earliest(int x)const{
   for(int i=0;i<count;i++)if(x<=intervals[i].r)return max(x,intervals[i].l);
   return never;
 }
 int latest(int x)const{
   for(int i=count-1;i>=0;i--)if(x>=intervals[i].l)return min(x,intervals[i].r);
   return -never;
 }
 int three(int gap)const{return earliest(gap+earliest(gap+earliest(0)));}
};
struct Scene{
 Ball b[9]; int n=0;
 void place(int distance,int depth){
    for(int j:{0,1})b[0].e[j]={{edge(distance,j),0},0};
    b[0].depth=depth;n=1;
 }
 void add(int depth,initializer_list<pair<int,Range>> edges){
  assert(n<9);
  for(int z:{0,1}){
   Vec v=b[0].e[z].loc;
   Vec tail[7];int width[7],i=0,phase=0;
   for(auto item:edges){
      phase-=item.second.mid();
      tail[i]=v;width[i]=item.second.hw();i++;
      v=v+ray(item.first,phase,z);
   }
   Z error=2*i;
   for(int j=0;j<i;j++){
     Z a=(v-tail[j]).sq(),l=Z(sqrt(double(a)))+1;
     assert(l>0&&l<1000000000&&l*l>=a);
     error+=rotate_bound(l+2*i,width[j]);
   }
   b[n].e[z]={v,error};
  }
  b[n++].depth=depth;
 }
 void apply(Arcs &ar,int t,int level,int first_point=1)const{
   for(int i=first_point;i<n&&ar.count;i++)ar.exclude(b[i],level,t);
 }
};
struct Audit{Z boxes=0;void visit(){++boxes;}};
template<class Continue> void divide(Range x,Range y,Continue f0){
 if(x.size()>=y.size()){
    if(x.size()<2)throw runtime_error("unresolved two-angle box");
    f0(x.left(),y);f0(x.last(),y);
 }else{
    if(y.size()<2)throw runtime_error("unresolved two-angle box");
    f0(x,y.left());f0(x,y.last());
 }
}
// Ceiling certificate and the two direct kite cases.
struct Aux:Audit {
 void ceiling(Range e,Range v){
   visit();
   v.l=max(v.l,h.lower(e.r));
   int room=halfturn-v.l-(enclosure(cap_table,e.l).l+D/8);
   if(v.empty()||room<=h.sep)return;
   Scene obj; obj.place(H,3);
   obj.add(2,{{-F,v}});obj.add(3,{{-F,v},{F,e}});
   if(!obj.b[1].ok(4)||!obj.b[2].ok(4))return;
   Arcs possible(k);obj.apply(possible,K,5);
   int top=possible.three(k.sep);
   if(top>turn||k.need(turn-top)>=room)return;
   if(max(e.size(),v.size())<=1)fprintf(stderr,"ceiling e=%.6f beta=%.6f\n",e.l*1./D,v.l*1./D);
   divide(e,v,[&](Range a,Range b){ceiling(a,b);});
 }
 void kite(bool outer,Range w,Range q){
   visit();
   int t=outer?P:B,u=t-10;
   // The long-to-short edge ratio increases with tau.
   Z tl=edge(t,0),ul=edge(u,0),tr=edge(t,1),ur=edge(u,1);
   int l=w.l/2,r=(w.r+1)/2;
   if(tl*(sn(l)-1)>ul*T)return;
   int x=max(0,first(0,right,[=](int z){return ul*(sn(z)+1)>=tl*(sn(l)-1);})-1);
   int y=min(right,first(0,right,[=](int z){return ur*(sn(z)-1)>=tr*(sn(r)+1);}));
   int m0=outer?d.mu:f.mu;
   int b=min(halfturn-m0,y+r);
   if(x+l>b)return;
   int L=halfturn-f.mu-f.sep;
   if(outer){
     // The sum of both reversed leans is twice the apex half-angle.
     q.l=max(q.l,2*x-L);
     if(q.empty()||100*(floorP(q.l)+floorP(2*x-q.r)-2*b)+121*(w.l-120*D)>0)return;
   }else{
     q.r=min(q.r,b+L); if(q.empty())return;
     int j=needC(2*x-cap[q.r]);
     if(j>b+L||100*(w.l-ceilP(b-q.l))>=58*(b-j))return;
   }
   if(max(w.size(),q.size())<=1)fprintf(stderr,"kite %d g=%.6f q=%.6f\n",outer,w.l*1./D,q.l*1./D);
   divide(w,q,[&](Range a,Range c){kite(outer,a,c);});
 }
 void run(array<Z,3>& totals){
   ceiling({f.sep,turn-2*f.mu-f.sep},{h.mu,turn-h.mu-2*h.sep});
   totals[0]+=boxes;boxes=0;
   kite(false,{d.sep,halfturn},{f.sep,turn-2*f.mu-f.sep});
   totals[1]+=boxes;boxes=0;
   kite(true,{p.sep,halfturn},{f.mu+f.sep-halfturn,halfturn-f.mu-f.sep});
   totals[2]+=boxes;boxes=0;
 }
};
// At a level-3 center: constrain its three level-4 shots, then ask
// if each shot could itself have three level-5 children.
struct Children{
 const Scene &scene; Arcs legal; int l[3],r[3];
 Children(const Scene &x,int e=turn):scene(x),legal(h){
    legal.trim(h.mu,turn-h.lower(e));
    scene.apply(legal,H,4);
    l[0]=legal.earliest(0);
    l[1]=legal.earliest(l[0]+h.sep);
    l[2]=legal.earliest(l[1]+h.sep);
    r[2]=legal.latest(turn);
    r[1]=legal.latest(min(r[2]-h.sep,halfturn+cap[e]));
    r[0]=legal.latest(r[1]-h.sep);
 }
 int gap()const{
    for(int i=0;i<3;i++)if(l[i]>r[i])return never;
    return max({f.sep,needC(l[1]-halfturn),h.need(turn-l[2])});
 }
 bool feasible(int i,Range a){
    int lo=i?k.lower(a.r-l[i-1]):k.mu;
    int hi=i==2?turn-k.mu:turn-k.lower(r[i+1]-a.l);
    if(hi-lo<2*k.sep)return false;
    Arcs cand(k);cand.trim(lo,hi);
    End origins[2];
    for(int j:{0,1})origins[j]={ray(H,a.mid(),j),2+rotate_bound(edge(H,j)+edge(K,j),a.hw())};
    for(int j=0;j<scene.n&&cand.count;j++)cand.exclude(scene.b[j],5,K,origins,a.mid()+halfturn);
    return cand.three(k.sep)<=hi;
 }
 template<bool low> bool extreme(int i,Range a,int step){
   if(a.empty()||!feasible(i,a))return false;
   if(a.size()<=step){
      if(low)l[i]=a.l;else r[i]=a.r;return true;
   }
   return extreme<low>(i,low?a.left():a.last(),step)||extreme<low>(i,low?a.last():a.left(),step);
 }
 template<bool low> bool reduce(int i,int step){
    for(int jj=0;jj<legal.count;jj++){
       int j=low?jj:legal.count-1-jj;
       Range x={max(l[i],legal.intervals[j].l),min(r[i],legal.intervals[j].r)};
       if(extreme<low>(i,x,step))return true;
    }
    return false;
 }
 int extend(int step){
   if(gap()==never)return never;
   for(int rep=0;rep<2;rep++){
      bool changed=false;
      for(int i:{1,0,2}){
        int a=l[i],b=r[i];
        if(i>0)l[i]=max(l[i],l[i-1]+h.sep);
        if(i<2)r[i]=min(r[i],r[i+1]-h.sep);
        if(l[i]>r[i]||!reduce<true>(i,step)||!reduce<false>(i,step))return never;
        if(l[i]>a||r[i]<b)changed=true;
      }
      if(!changed)break;
   }
   return gap();
 }
};
// A five-angle box (g,a,b,u,v). Internal gaps use a=b=0.
struct Box{
 Range g,a,b,u,v;
 Box reflected()const{return {g,b,a,v,u};}
 int widest()const{return max({g.size(),a.size(),b.size(),u.size(),v.size()});}
 // The two scenes are local views from a first layer-three child. A
 // same-level obstacle is allowed to be this very child, for root gaps.
 bool build(bool outer,Scene &s,Range e={0,-1},Range j={0,-1})const{
    s.place(F,2);s.add(1,{{-B,u}});
    if(outer){
      s.add(0,{{-B,u},{P,a}});
      s.add(1,{{-B,u},{P,a},{-P,g}});
      s.add(2,{{-B,u},{P,a},{-P,g},{B,b}});
      s.add(3,{{-B,u},{P,a},{-P,g},{B,b},{-F,v}});
    }else{
      s.add(2,{{-B,u},{B,g}});
      s.add(3,{{-B,u},{B,g},{-F,v}});
    }
    if(!e.empty()&&!j.empty()){
      s.add(3,{{-F,{-e.r,-e.l}}});
      Range t={v.l+j.l,v.r+j.r};
      if(outer)s.add(3,{{-B,u},{P,a},{-P,g},{B,b},{-F,t}});
      else s.add(3,{{-B,u},{B,g},{-F,t}});
    }
    for(int i=1;i<s.n;i++){
       bool same=(outer&&s.b[i].depth==3)||(!e.empty()&&i==s.n-1);
       if(!s.b[i].ok(3,same))return false;
    }
    return true;
 }
 bool restrict_u(Range &x,int &maxlean)const{
    Scene q;q.place(B,1);
    q.add(0,{{-P,a}});
    q.add(1,{{-P,a},{P,g}});
    q.add(2,{{-P,a},{P,g},{-B,b}});
    for(int i=1;i<q.n;i++)if(!q.b[i].ok(2))return false;
    Arcs window(f);q.apply(window,F,3);
    x.l=window.earliest(x.l);
    int last=window.latest(turn),mid=window.latest(last-f.sep);
    x.r=window.latest(min(x.r,mid-f.sep));
    if(x.empty())return false;
    int next=window.earliest(x.l+f.sep);
    maxlean=min(maxlean,halfturn-next);
    return window.earliest(next+f.sep)<=last;
 }
};
// Two coupled inequalities. Every surviving interval is subdivided;
// reaching tick size without proving the target throws, never accepts.
struct Tree : Audit {
 bool outer;
 Z deep=0;
 static constexpr int margin=0;
 bool excluded(const Box& b,int L,int R)const{
   if(outer)return 100*(b.a.l+b.b.l+floorP(-L)+floorP(-R)-turn)+121*(b.g.l-120*D)>margin;
   return 100*(b.g.l-ceilP(L))-58*R>=margin;
 }
 int minlean(const Box& b,int side,int other)const{
   int low=f.mu+f.sep-halfturn,high=-low;
   return first(low,high,[&](int t){return !excluded(b,side?other:t,side?t:other);})-1;
 }
 void visit(Box b){
   ++boxes;
   if(outer){
      b.a.l=max(b.a.l,d.lower(b.g.r));b.b.l=max(b.b.l,b.a.l);
      b.a.r=min(b.a.r,b.b.r);
   }else{
      b.u.l=max(b.u.l,f.lower(b.g.r));b.v.l=max(b.v.l,f.lower(b.g.r));
   }
   if(b.a.empty()||b.b.empty()||b.u.empty()||b.v.empty())return;
   int L=halfturn-b.u.l-f.sep,R=halfturn-b.v.l-f.sep;
   if(excluded(b,L,R))return;
   if(outer&&b.widest()<=70*D){
      if(!b.restrict_u(b.u,L)||!b.reflected().restrict_u(b.v,R)||excluded(b,L,R))return;
   }
   b.u.r=min(b.u.r,halfturn-f.sep-minlean(b,0,R));
   b.v.r=min(b.v.r,halfturn-f.sep-minlean(b,1,L));
   if(b.u.empty()||b.v.empty())return;
   int size=b.widest();
   if(size<=70*D){
      Scene s,t;
      if(!b.build(outer,s)||!b.reflected().build(outer,t))return;
      int e=Children(s).gap(),j=Children(t).gap();
      if(e>=never||j>=never)return;
      L=min(L,halfturn-b.u.l-e);R=min(R,halfturn-b.v.l-j);
      if(excluded(b,L,R))return;
      if(size<=4*D){
        deep++;
        for(int i=0;i<2;++i){
           int l0=L,r0=R;
           Range E={e,halfturn-b.u.l-minlean(b,0,R)};
           Range J={j,halfturn-b.v.l-minlean(b,1,L)};
           if(E.empty()||J.empty()||!b.build(outer,s,E,J)||!b.reflected().build(outer,t,J,E))return;
           int step=max(D/32,size/2);
           e=max(e,Children(s,E.r).extend(step));
           if(e>=never)return;
           L=min(L,halfturn-b.u.l-e);if(excluded(b,L,R))return;
           j=max(j,Children(t,J.r).extend(step));
           if(j>=never)return;
           R=min(R,halfturn-b.v.l-j);if(excluded(b,L,R))return;
           if(L==l0&&R==r0)break;
        }
      }
   }
   if(size<=1){
      fprintf(stderr,"Unresolved: ");
      for(auto x:{b.g,b.a,b.b,b.u,b.v})fprintf(stderr,"%.5f ",double(x.l)/D);
      fprintf(stderr,"L,R=%.5f %.5f\n",double(L)/D,double(R)/D);
      throw runtime_error("unresolved five-angle box");
   }
   for(Range *x:{&b.g,&b.a,&b.b,&b.u,&b.v}){
     if(x->size()!=size)continue;
     Range a=*x;
     *x=a.left();visit(b);*x=a.last();visit(b);return;
   }
   throw runtime_error("split failure");
 }
 void run(bool root){
    outer=root;boxes=0;deep=0;
    Range w=outer?Range{p.sep,turn-2*p.sep}:Range{d.sep,turn-2*d.mu-d.sep};
    Range a=outer?Range{d.mu,turn-d.mu-2*d.sep}:Range{0,0};
    Range u={f.mu,turn-f.mu-2*f.sep};
    visit({w,a,a,u,u});
    printf("  %s: %ld boxes, %ld extended\n",root?"root":"inner",long(boxes),long(deep));
 }
};
// Every interval between consecutive cuts is checked as a closed
// real interval. The two partitions need not match: the ceiling and
// kite inequalities are first established globally, then used below.
constexpr int aux_cuts[]={
 0,125000,250000,375000,500000,625000,750000,875000,906250,921875,
 937500,945312,953125,960937,968750,972656,976562,980468,984375,
 988281,992187,996093,998046,1000000};
constexpr int tree_cuts[]={0,500000,750000,900000,1000000};
template<size_t N,class Function> void cover(const int (&cuts)[N],Function test){
   assert(cuts[0]==0&&cuts[N-1]==M);
   for(size_t i=1;i<N;i++){
      tau={cuts[i-1],cuts[i]};
      assert(tau.l<tau.r);
      constants();test();
   }
}
int main(){
 try{
   array<Z,3> totals={};
   cover(aux_cuts,[&](){Aux a; a.run(totals);});
   printf("ceiling: %ld; internal kites: %ld; root kites: %ld\n",
          long(totals[0]),long(totals[1]),long(totals[2]));
   Z all=totals[0]+totals[1]+totals[2];
   cover(tree_cuts,[&](){
      printf("tau in [%d,%d] / 1000000\n",tau.l,tau.r);fflush(stdout);
      Tree t;t.run(false);all+=t.boxes;fflush(stdout);
      t.run(true);all+=t.boxes;fflush(stdout);
   });
   printf("PASS: %ld boxes covering all R >= 34/5.\n",long(all));
   return 0;
 }catch(const exception &e){fprintf(stderr,"FAIL: %s\n",e.what());return 2;}
}
