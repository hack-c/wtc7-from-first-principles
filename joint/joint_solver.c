/* v2. Whole-building explicit dynamics: corotational fibre beams (3 sections x 8 steel fibres + slab fibre, EN 1993-1-2 curves,
   separate flange/web temperatures), cracked reinforced slab shells (membrane + bending), connections that shear and walk
   off seats, buckling, thermal strain/softening, floor-on-floor contact. SI units. See README for the equations. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef double D; typedef int I;
#define RD(p,n,f) do{ if(fread(p,sizeof(*(p)),(n),f)!=(size_t)(n)){fprintf(stderr,"short read %s\n",#p);exit(2);} }while(0)
#define NEW(T,n) ((T*)calloc((n)+1,sizeof(T)))
static D QT=224e3; /* 80 kN/m slab tension x 2.8 m beam spacing */
static inline D qst(D qs,D k){D q=qs*k;return q<QT?q:QT;}
static D MUJ=.3,SLIPMAX=.02; static int BEAR=0; /* BEAR=1: thrust is taken by end bearing, bolts yield up to SLIPMAX in tension */
static I N,NE,NS,NC,NM,NFL; static D *X0,*x,*v,*f,*w,*tq,*R,*m,*mw,*Jr,*W; static I *fixd,*nfl;
/* elements */
typedef struct{I a,b,role,fl;I rig[2];D cap[2];D L,A,Iy,Iz,Jt,Wy,Wz,lam,fy;D e1[3],e2[3],e3[3];D eb,thp[4];D pb;D T;I dead;I broke[2];D N;D qs;D sl[2];
 D As,Nc,yc,weld[2],af,aw,yf,zf,psi,Tz[3],Tc,Tmax; D jc[2]; float ez[3],fpz[3],fyz[3],kh[3],et[3],kcf,etc; I el,fr; float ep[3][8],kp[3][8],epc[3];}El;
static El*E;
typedef struct{I a,b,c,hot,torn,tn[2],dead;D Bi[4],A0,rib[2],t,mesh,deck,wu,h;D em[2],pd,ecm,cr_[2],ft,fc,Ec,Tc,Td,dT,Tm,Tth;float km,kd,kc,kec,kct;}Sp; static Sp*S; static D SLF=1;
typedef struct{I n[4],s,q;D Le,w,rn,pp;}Hg; static Hg*G; static I NG=0;
typedef struct{I c,n,e,type,state,fl;D cap,ta,tl;D s[2];D d0;}Cn; static Cn*C; /* type 0 bolted web, 1 seat interior, 2 seat exterior */
static D tab(const D*xs,const D*ys,I n,D t){if(t<=xs[0])return ys[0];for(I i=1;i<n;i++)if(t<xs[i])return ys[i-1]+(ys[i]-ys[i-1])*(t-xs[i-1])/(xs[i]-xs[i-1]);return ys[n-1];}
static const D TT[]={20,100,200,300,400,500,600,700,800,900,1000,1200};
static const D KY[]={1,1,1,1,1,.78,.47,.23,.11,.06,.04,.001},KE[]={1,1,.9,.8,.7,.6,.31,.13,.09,.0675,.045,.001};
static const D KB[]={1,.968,.935,.903,.775,.55,.22,.1,.067,.033,.01,.001};
static const D KCc[]={1,1,.95,.85,.75,.6,.45,.3,.15,.08,.04,.001};
static D *ky,*ke,*kb,*kc; /* 1C lookup */
static inline D lk(const D*t,D T){I i=(I)T;return t[i<0?0:i>1199?1199:i];}
static inline D eth(D T){return 1.2e-5*T+0.4e-8*T*T-2.416e-4;}
static inline D dot(const D*a,const D*b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
static inline void cr(const D*a,const D*b,D*c){c[0]=a[1]*b[2]-a[2]*b[1];c[1]=a[2]*b[0]-a[0]*b[2];c[2]=a[0]*b[1]-a[1]*b[0];}
static inline void rot(const D*r,const D*a,D*o){for(I i=0;i<3;i++)o[i]=r[3*i]*a[0]+r[3*i+1]*a[1]+r[3*i+2]*a[2];}
static const D ES=2.0e11; static D BETA=5e-5,HR=0.35; static D EPSR=0.12;
static long nbuck,nyield; static FILE*ev; static D tnow,fireclock;
static void event(const char*k,I id,I fl,const D*p){ if(ev) fprintf(ev,"%.3f,%.2f,%s,%d,%d,%.1f,%.1f,%.1f\n",tnow,fireclock,k,id,fl,p[0],p[1],p[2]); }


static const D KP[]={1,1,.807,.613,.42,.36,.18,.075,.05,.0375,.025,.001};
static const D KEC[]={1,.625,.432,.304,.188,.10,.045,.022,.009,.004,.0015,.0005};
static D TCF=.75; /* connection temperature, EN 1993-1-2 Annex D: 0.62 to 0.88 of the bottom flange, mean 0.75 */
static D VSL=41e3; /* slab shear at a studded beam end: 0.17 sqrt(fc) x 0.1 m x 0.5 m (ACI 318) */
static D *kpt,*kec; static D EUS=.18;
static const D FYs[8]={-1,-1,-.75,-.25,.25,.75,1,1},FZs[8]={-1,1,0,0,0,0,-1,1}; static const I FZn[8]={0,0,1,1,1,1,2,2};
static void fibgeom(El*q){ /* equivalent I-section reproducing A, Iz, Zz and Zy */
 D r=q->Iz*q->A/(q->Wz*q->Wz),ph=.99,best=1e9; for(D p=.34;p<=1.0001;p+=.005){D g=(p+.3125*(1-p))/((.5+.5*p)*(.5+.5*p)); if(fabs(g-r)<best){best=fabs(g-r);ph=p;}}
 D F=ph*q->A,Wb=q->A-F; q->af=F/4;q->aw=Wb/4;q->yf=q->Wz/(F+.5*Wb);q->zf=q->Wy/F; }
static void tempz(El*q){ q->T=q->Tz[1]; for(I k=0;k<3;k++){D T=q->Tz[k];if(T>q->Tmax)q->Tmax=T;q->ez[k]=ES*lk(ke,T);q->fyz[k]=q->fy*lk(ky,T);q->fpz[k]=q->fy*lk(kpt,T);q->kh[k]=T<300?.25:T<400?.25*(400-T)/100:0;q->et[k]=T>20.5?eth(T):0;}
 q->kcf=lk(kc,q->Tc);q->etc=q->Tc>20.5?9e-6*(q->Tc-20):0; if(q->Tz[0]>60||q->Tz[1]>60||q->Tz[2]>60){ if(q->el){q->el=0;} } }
static D FLB=.5; /* flange beside the joint buckles locally, as at Cardington: half its yield force remains */
static D GAP=.03,JON=1; /* rotation (rad) at which a cold beam end closes its 13 mm gap; expansion closes it sooner */
static inline D ultbolt(const El*q){D t=TCF*q->Tmax;return t<500?1:t<800?1-.4*(t-500)/300:.6;} /* bolts do not regain strength once overheated */
static inline D hogj(const El*q,I e,D rot_){ /* moment strength of a bolted end once its bottom flange bears on the support */
 if(q->role!=1||q->jc[e]<=0||JON==0)return 0; D gap=GAP*(1-q->et[0]/.003); if(gap>0&&fabs(rot_)<gap)return 0; D Tj=TCF*q->Tz[0],F=FLB*2*q->af*q->fy*lk(ky,Tj),Ft=.5*(q->jc[e]<5e5?q->jc[e]:5e5)*fmin(lk(kb,TCF*q->T),ultbolt(q))+(q->Nc>0?60e3:30e3)*q->kcf; return (F<Ft?F:Ft)*2*q->yf*.85; }
static void elements(void){
 for(I i=0;i<NE;i++){El*q=E+i; if(q->dead)continue; I a=q->a,b=q->b; D c[3];
  for(I k=0;k<3;k++)c[k]=x[3*b+k]-x[3*a+k];
  D l=sqrt(dot(c,c)); if(l<.02*q->L||l>3*q->L){q->dead=1;event("member_lost",i,q->fl,x+3*a);continue;} for(I k=0;k<3;k++)c[k]/=l;
  D L=q->L,wF=4*q->af/q->A,wW=1-wF; D EA=q->A*(.5*wF*(q->ez[0]+q->ez[2])+wW*q->ez[1]),Np=q->A*(.5*wF*(q->fyz[0]+q->fyz[2])+wW*q->fyz[1]),kY=Np/(q->fy*q->A),kE=EA/(ES*q->A);
  D eps0=(l-L)/L-q->eb,N;
  D ta[3],tb[3],ua[3],ub[3],g2[3],g3[3]; rot(R+9*a,q->e1,ta);rot(R+9*b,q->e1,tb);rot(R+9*a,q->e2,ua);rot(R+9*b,q->e2,ub);
  for(I k=0;k<3;k++)g2[k]=ua[k]+ub[k]; D pr=dot(g2,c);for(I k=0;k<3;k++)g2[k]-=pr*c[k]; D gn=sqrt(dot(g2,g2)); I flat=gn<1e-3;
  D M[4]={0,0,0,0},th[4]={0,0,0,0}; if(!flat){for(I k=0;k<3;k++)g2[k]/=gn; cr(c,g2,g3); th[0]=dot(ta,g2);th[1]=dot(tb,g2);th[2]=-dot(ta,g3);th[3]=-dot(tb,g3);}
  I r0=q->rig[0],r1=q->rig[1]; D GA=q->As*ES*kE/2.6;
  if(q->el){ N=EA*eps0; D Iz=q->Iz; if(q->Nc>0){D ac=q->Nc/.0015/ES;Iz+=.6*ac*q->A/(ac+q->A)*q->yc*q->yc;}
   D ph=12*ES*Iz/(GA*L*L); for(I p=0;p<2;p++){D K=ES*(p?q->Iy:Iz)/L,f1=p?0:ph,ti=th[2*p],tj=th[2*p+1];
    if(r0&&r1){M[2*p]=K*((4+f1)*ti+(2-f1)*tj)/(1+f1);M[2*p+1]=K*((4+f1)*tj+(2-f1)*ti)/(1+f1);} else if(r0)M[2*p]=3*K*ti/(1+f1/4);else if(r1)M[2*p+1]=3*K*tj/(1+f1/4);}
   q->psi=(M[0]+M[1])/L/GA; D u=0;for(I e=0;e<2;e++){D z=fabs(M[e])/(q->Wz*q->fy)+fabs(M[2+e])/(q->Wy*q->fy);if(z>u)u=z;} if(u+fabs(N)/Np>.6||fabs(eps0)>.003)q->el=0; }
  if(!q->el){
   if(!q->fr){q->fr=1; if(!r0){q->thp[0]=th[0]+.5*th[1];q->thp[2]=th[2]+.5*th[3];} if(!r1){q->thp[1]=th[1]+.5*th[0];q->thp[3]=th[3]+.5*th[2];} }
   D t0=th[0]-q->thp[0]-q->psi,t1=th[1]-q->thp[1]-q->psi,t2=th[2]-q->thp[2],t3=th[3]-q->thp[3]; static const D ci[3]={-4,-1,2},cj[3]={-2,1,4},wt[3]={1/6.,4/6.,1/6.};
   N=0;M[0]=M[1]=M[2]=M[3]=0; I alive=1;
   for(I s=0;s<3;s++){ D kz=(ci[s]*t0+cj[s]*t1)/L,kyy=(ci[s]*t2+cj[s]*t3)/L,Ns=0,Mz=0,My=0; I liv=0;
    for(I k=0;k<8;k++){ if(q->kp[s][k]>8)continue; liv=1; I z=FZn[k]; D y=FYs[k]*q->yf,zz=FZs[k]*q->zf,ar=k>1&&k<6?q->aw:q->af,ee=q->ez[z],e=eps0-y*kz+zz*kyy-q->et[z]-q->ep[s][k],sg=ee*e;
     D kp=q->kp[s][k],sy; if(kp<.02){D u=1-kp/.02;sy=q->fpz[z]+(q->fyz[z]-q->fpz[z])*sqrt(1-u*u);} else {D h=(kp-.02)/.04;sy=q->fyz[z]*(1+q->kh[z]*(h>1?1:h));}
     if(sg>sy||sg<-sy){D d=sg>0?(sg-sy)/ee:(sg+sy)/ee;q->ep[s][k]+=d;q->kp[s][k]+=fabs(d);sg=sg>0?sy:-sy;
      D lim=EUS; if(s!=1&&z!=1&&q->weld[s>0]>0)lim=q->weld[s>0]; if(q->ep[s][k]>lim){q->kp[s][k]=9;if(z!=1)event(lim<EUS?"weld_fracture":"flange_rupture",i,q->fl,x+3*(s==2?b:a));continue;}}
     Ns+=sg*ar;Mz-=sg*ar*y;My+=sg*ar*zz; }
    if(!liv)alive=0;
    if(q->Nc>0){ D kk=q->Nc/.0015*q->kcf,F=kk*(eps0-q->yc*kz-q->etc-q->epc[s]); if(F>0)F=0; else if(F<-q->Nc*q->kcf){q->epc[s]+=(F+q->Nc*q->kcf)/kk;F=-q->Nc*q->kcf;} Ns+=F;Mz-=F*q->yc; }
    N+=wt[s]*Ns;M[0]+=wt[s]*ci[s]*Mz;M[1]+=wt[s]*cj[s]*Mz;M[2]+=wt[s]*ci[s]*My;M[3]+=wt[s]*cj[s]*My; }
   if(!alive){q->dead=1;event("member_rupture",i,q->fl,x+3*a);continue;}
   for(I p=0;p<2;p++){D K=4*ES*kE*(p?q->Iy:q->Iz*(q->Nc>0?1.8:1))/L; if(!r0){D m=M[2*p],k=0; if(!p&&m>0){D j=hogj(q,0,q->thp[0]);k=m<j?m:j;} q->thp[2*p]+=.5*(m-k)/K;M[2*p]=k;} if(!r1){D m=M[2*p+1],k=0; if(!p&&m<0){D j=hogj(q,1,q->thp[1]);k=-m<j?m:-j;} q->thp[2*p+1]+=.5*(m-k)/K;M[2*p+1]=k;}}
   {D g=12*ES*q->Iz*2/(q->As*ES/2.6*L*L),rx=g<1?.3:.3/g; q->psi+=rx*((M[0]+M[1])/L/GA-q->psi);}
  }
  if(N<0){ /* column-curve strength, then three-hinge post-buckling path */
   D ly=q->lam*sqrt(q->fy*kY/(ES*kE))/M_PI, ph=.5*(1+.34*(ly-.2)+ly*ly); D ch=ly<.2?1:1/(ph+sqrt(ph*ph-ly*ly)); if(ch>1)ch=1;
   D cap=ch*Np+q->Nc*q->kcf; if(q->pb>0){D mp=(q->Wy<q->Wz?q->Wy:q->Wz)*q->fy*kY; D c2=4*mp/sqrt(2*q->pb*L); if(c2<cap)cap=c2;}
   if(-N>cap){D de=(-N-cap)/EA;q->eb-=de; if(q->pb==0&&q->role==0)event("column_buckle",i,q->fl,x+3*a);
     q->pb+=de*L;N=-cap; if(sqrt(2*q->pb/L)>2*HR){q->dead=1;event(q->role==0?"column_crushed":"member_crushed",i,q->fl,x+3*a);continue;}}}
  q->N=N;
  D rv=0;for(I k=0;k<3;k++)rv+=(v[3*b+k]-v[3*a+k])*c[k];
  D Nd=N; {D vis=BETA*EA/L*rv,lim=.3*(Np*.2+fabs(N));Nd+=vis>lim?lim:vis<-lim?-lim:vis;}
  if(flat){ for(I k=0;k<3;k++){D fo=Nd*c[k];f[3*a+k]+=fo;f[3*b+k]-=fo;} continue;}
  D tw=dot(ub,g3)-dot(ua,g3),Mx=ES*kE/2.6*q->Jt/L*tw,ml=.3*q->Wy*q->fy*kY; if(Mx>ml)Mx=ml; if(Mx<-ml)Mx=-ml;
  D Vy=(M[0]+M[1])/l,Vz=(M[2]+M[3])/l;
  for(I e=0;e<2;e++)if(q->cap[e]>0){D vv=sqrt(Vy*Vy+Vz*Vz),cb=q->cap[e]*fmin(lk(kb,TCF*q->T),ultbolt(q)); if(q->Nc>0){vv-=VSL*q->kcf;if(vv<0)vv=0;} if(vv>cb){q->dead=1;event("beam_connection",i,q->fl,x+3*(e?b:a));break;}
     D at=sqrt(cb*cb-vv*vv); if(N>at){q->sl[e]+=(N-at)/EA*L;q->eb+=(N-at)/EA;if(q->sl[e]>SLIPMAX){q->dead=1;event("beam_pulled_out",i,q->fl,x+3*(e?b:a));break;}} }
  if(q->dead)continue;
  if(q->role==1&&nfl[a]+nfl[b]>-2&&x[3*a+2]-X0[3*a+2]>-1.5){ /* roll restraint by the slab, about the beam's own axis only */
   D hx=-c[1],hy=c[0],hn=sqrt(hx*hx+hy*hy); if(hn>.3){hx/=hn;hy/=hn; D cp=7e3*L*.5,kr=5e5*L*.5,ra=-kr*(ua[0]*hx+ua[1]*hy),rb=-kr*(ub[0]*hx+ub[1]*hy); if(ra>cp)ra=cp;if(ra<-cp)ra=-cp;if(rb>cp)rb=cp;if(rb<-cp)rb=-cp; ra=-ra;rb=-rb; for(I k=0;k<3;k++){tq[3*a+k]+=ra*c[k];tq[3*b+k]+=rb*c[k];} } }
  for(I k=0;k<3;k++){ D fo=Nd*c[k]-Vy*g2[k]+Vz*g3[k]; f[3*a+k]+=fo;f[3*b+k]-=fo;
   tq[3*a+k]+=-M[0]*g3[k]-M[2]*g2[k]+Mx*c[k]; tq[3*b+k]+=-M[1]*g3[k]-M[3]*g2[k]-Mx*c[k]; }
 }}
/* slab: rotating smeared-crack membrane. Concrete in compression; mesh (tears at a crack opening wu) and deck (along ribs) in tension */
static D BND=1; /* DBG_BEND */
static D ECS=1.5e10,FCS=.85*24e6;
static void tempt(Sp*q){ q->kct=q->Tc<100?1:q->Tc<600?1-(q->Tc-100)/500:0; q->km=lk(ky,q->Tm);q->kd=lk(ky,q->Td);q->kc=lk(kc,q->Tc);q->kec=lk(kec,q->Tc); }
static inline D wire(Sp*q,I d,D e){ /* one set of mesh wires, elastic-plastic, slack in compression */
 if(q->tn[d])return 0; D E_=q->mesh/.0025,s=E_*(e-q->em[d]),y=q->mesh*q->km; if(s<=0)return 0; if(s>y){q->em[d]+=(s-y)/E_;s=y; if(q->em[d]>q->wu/.30){q->tn[d]=1;q->torn=q->tn[0]&&q->tn[1];event("mesh_torn",(I)(q-S),nfl[q->a],x+3*q->a);return 0;}} return s*SLF; }
static inline D sheet(Sp*q,D e){ D E_=q->deck/.0015,s=E_*(e-q->pd),y=q->deck*q->kd; if(s<=0||q->pd>.12)return 0; if(s>y){q->pd+=(s-y)/E_;s=y;} return s*SLF; }
static D KFT=.5; /* half the cracking strength: long-term and shrinkage loss, EN 1992 tension stiffening */
static inline D tenc(Sp*q,D e,D c2){ /* uncracked or partly cracked concrete in tension; strength gone at 600 C and at ten times the cracking strain */
 D*h=q->cr_,ec=q->ft/q->Ec,em=h[0]*c2+h[1]*(1-c2); if(e>em){em=e; if(c2>.5){if(e*c2>h[0])h[0]=e*c2;} if(c2<=.5){if(e*(1-c2)>h[1])h[1]=e*(1-c2);} if(c2<.8&&c2>.2){if(e*c2>h[0])h[0]=e*c2;if(e*(1-c2)>h[1])h[1]=e*(1-c2);}}
 if(em<=ec)return q->Ec*q->t*q->kct*e; if(em>10*ec)return 0; return q->ft*q->t*q->kct*(10*ec-em)/(9*ec)*e/em; }
static inline D conc(Sp*q,D e,D c2){ if(e>=0)return tenc(q,e,c2); D c=-e,cm=c>q->ecm?(q->ecm=c):q->ecm; if(cm<1e-12)return 0; D F=q->fc*q->t*q->kc,s=q->Ec*q->t*q->kec*cm; if(s>F)s=F; if(cm>.02)s*=cm>.05?.2:1-.8*(cm-.02)/.03; return s*e/cm; }
static void slabs(void){
 for(I i=0;i<NS;i++){Sp*q=S+i; if(q->dead)continue; const D*A=x+3*q->a,*B=x+3*q->b,*Cc=x+3*q->c; D F[3][2]; const D*bi=q->Bi;
  for(I k=0;k<3;k++){D u=B[k]-A[k],w_=Cc[k]-A[k];F[k][0]=u*bi[0]+w_*bi[2];F[k][1]=u*bi[1]+w_*bi[3];}
  D et_=q->Tth>20.5?9e-6*(q->Tth-20):0; D c00=0,c11=0,c01=0;for(I k=0;k<3;k++){c00+=F[k][0]*F[k][0];c11+=F[k][1]*F[k][1];c01+=F[k][0]*F[k][1];}
  D exx=.5*(c00-1)-et_,eyy=.5*(c11-1)-et_,exy=.5*c01; D av=.5*(exx+eyy),df=.5*(exx-eyy),r=sqrt(df*df+exy*exy); D e1=av+r,e2=av-r,cs2=r>1e-14?df/r:1,sn2=r>1e-14?exy/r:0;
  if(e1>.35||e2<-.35){q->dead=1;continue;}
  D rx=q->rib[0],ry=q->rib[1]; D s1=conc(q,e1,.5*(1+(rx*rx-ry*ry)*cs2+2*rx*ry*sn2)),s2=conc(q,e2,.5*(1-(rx*rx-ry*ry)*cs2-2*rx*ry*sn2)),sm=.5*(s1+s2),sd=.5*(s1-s2),sxx=sm+sd*cs2,syy=sm-sd*cs2,sxy=sd*sn2;
  D er=exx*rx*rx+eyy*ry*ry+2*exy*rx*ry,en=exx*ry*ry+eyy*rx*rx-2*exy*rx*ry; D tr=wire(q,0,er)+sheet(q,er),tn=wire(q,1,en); sxx+=tr*rx*rx+tn*ry*ry;syy+=tr*ry*ry+tn*rx*rx;sxy+=(tr-tn)*rx*ry;
  for(I k=0;k<3;k++){D p0=F[k][0]*sxx+F[k][1]*sxy,p1=F[k][0]*sxy+F[k][1]*syy; D gb=-q->A0*(p0*bi[0]+p1*bi[1]),gc=-q->A0*(p0*bi[2]+p1*bi[3]); f[3*q->b+k]+=gb;f[3*q->c+k]+=gc;f[3*q->a+k]-=gb+gc;} }
 for(I i=0;i<NG;i++){Hg*h=G+i;Sp*p=S+h->s,*q=S+h->q; if(!(p->hot|q->hot)||p->dead||q->dead)continue; const D*x1=x+3*h->n[0],*x2=x+3*h->n[1],*x3=x+3*h->n[2],*x4=x+3*h->n[3];
  D a13[3],a14[3],a24[3],a23[3],ed[3],n1[3],n2[3],cx_[3];for(I k=0;k<3;k++){a13[k]=x1[k]-x3[k];a14[k]=x1[k]-x4[k];a24[k]=x2[k]-x4[k];a23[k]=x2[k]-x3[k];ed[k]=x4[k]-x3[k];}
  cr(a13,a14,n1);cr(a24,a23,n2);D q1=dot(n1,n1),q2=dot(n2,n2),le=sqrt(dot(ed,ed)); if(q1<1e-6||q2<1e-6||le<1e-3)continue; cr(n1,n2,cx_); D sn=-dot(cx_,ed)/le/sqrt(q1*q2); if(sn>.95||sn<-.95)continue; D phi=asin(sn);
  D dT=.5*(p->dT+q->dT),t=.5*(p->t+q->t),kd=.5*(p->kd+q->kd),km=.5*(p->km+q->km),ms=.5*(p->mesh*(1-p->torn)+q->mesh*(1-q->torn))*SLF*km,dk=.5*(p->deck+q->deck)*SLF*kd*h->rn;
  D D_=.25*.5*(p->Ec+q->Ec)*.5*(p->kec+q->kec)*t*t*t/12+7e5*h->rn*kd+1e3,K=D_/h->w,m=K*(phi-9e-6*dT/t*h->w-h->pp),mp=3*dk*.7*t+ms*.5*t,mn=ms*.6*t+500; mp*=BND;mn*=BND; if(m>mp){h->pp+=(m-mp)/K;m=mp;}else if(m<-mn){h->pp+=(m+mn)/K;m=-mn;}
  D W=-m*h->Le,b1=W*le/q1,b2=W*le/q2,c1=W*dot(a14,ed)/le/q1,c2=W*dot(a24,ed)/le/q2,d1=-W*dot(a13,ed)/le/q1,d2=-W*dot(a23,ed)/le/q2;
  for(I k=0;k<3;k++){f[3*h->n[0]+k]+=b1*n1[k];f[3*h->n[1]+k]+=b2*n2[k];f[3*h->n[2]+k]+=c1*n1[k]+c2*n2[k];f[3*h->n[3]+k]+=d1*n1[k]+d2*n2[k];} }
}
typedef struct{I a,b,t,o;}Eg; static int cmpe(const void*a,const void*b){const Eg*p=a,*q=b;return p->a!=q->a?p->a-q->a:p->b-q->b;}
static void hinges(void){ Eg*g=NEW(Eg,3*NS);I n=0; for(I i=0;i<NS;i++){I v3[3]={S[i].a,S[i].b,S[i].c};for(I k=0;k<3;k++){I a=v3[k],b=v3[(k+1)%3];g[n++]=(Eg){a<b?a:b,a<b?b:a,i,v3[(k+2)%3]};}}
 qsort(g,n,sizeof(Eg),cmpe);G=NEW(Hg,3*NS/2+1); for(I i=0;i+1<n;i++)if(g[i].a==g[i+1].a&&g[i].b==g[i+1].b){Hg*h=G+NG++;I o1=g[i].o,o2=g[i+1].o,a=g[i].a,b=g[i].b; D u[2]={X0[3*o1]-X0[3*a],X0[3*o1+1]-X0[3*a+1]},w_[2]={X0[3*o1]-X0[3*b],X0[3*o1+1]-X0[3*b+1]}; if(u[0]*w_[1]-u[1]*w_[0]<0){I t=a;a=b;b=t;}
  h->n[0]=o1;h->n[1]=o2;h->n[2]=a;h->n[3]=b;h->s=g[i].t;h->q=g[i+1].t; D ex=X0[3*b]-X0[3*a],ey=X0[3*b+1]-X0[3*a+1];h->Le=sqrt(ex*ex+ey*ey);h->w=2*(S[h->s].A0+S[h->q].A0)/h->Le/3; D nx=ey/h->Le,ny=-ex/h->Le,rr=nx*S[h->s].rib[0]+ny*S[h->s].rib[1];h->rn=rr*rr;h->pp=0;i++;} free(g); }
static D KRS=2e6,MRS=2e4; static D KRT=2e7,KCN=3e8,SEATF=.3;
static void conns(void){ for(I i=0;i<NC;i++){Cn*q=C+i; if(q->state==2)continue; El*e=E+q->e; I a=3*q->c,b=3*q->n;
  if(q->type==3){ /* slab resting on steel: studs or puddle welds until they shear, then friction */
   D d[3],dv[3];for(I k=0;k<3;k++){d[k]=x[b+k]-x[a+k]-(X0[b+k]-X0[a+k]);dv[k]=v[b+k]-v[a+k];} D Tt=e->Tz[2],kk=fmin(.8*lk(ky,.8*Tt)/.8,lk(kc,.4*Tt)); if(q->state==4)kk=0;
   if(d[2]>.3||d[2]<-.5){q->state=2;continue;} D Fz=-KCN*d[2]-KCN*2e-4*dv[2]; if(Fz<0){D zc=.4*q->cap*kk; if(-Fz>zc)Fz=-zc;} 
   D mu=q->cap*kk+(Fz>0?.3*Fz:0),ex=d[0]-q->s[0],ey=d[1]-q->s[1],ff=KCN*sqrt(ex*ex+ey*ey); if(ff>mu){D r=mu/(ff+1e-9);q->s[0]=d[0]-r*ex;q->s[1]=d[1]-r*ey;ex*=r;ey*=r; if(q->state==0&&sqrt(q->s[0]*q->s[0]+q->s[1]*q->s[1])>q->ta){q->state=4;e->Nc=0;if(q->cap>1e5)event("stud_sheared",i,q->fl,x+a);} }
   D F[3]={-KCN*ex-(ff<mu?KCN*2e-4*dv[0]:0),-KCN*ey-(ff<mu?KCN*2e-4*dv[1]:0),Fz};for(I k=0;k<3;k++){f[b+k]+=F[k];f[a+k]-=F[k];} continue; }
  if(e->dead){q->state=2;continue;}
  D ax[3]; I o=(e->a==q->n)?e->b:e->a; for(I k=0;k<3;k++)ax[k]=x[3*o+k]-x[b+k]; ax[2]=0; D n=sqrt(dot(ax,ax)); if(n<1e-6)n=1e-6; ax[0]/=n;ax[1]/=n; D la[2]={-ax[1],ax[0]};
  D d[3],dv[3]; for(I k=0;k<3;k++){d[k]=x[b+k]-x[a+k]-(X0[b+k]-X0[a+k]);dv[k]=v[b+k]-v[a+k];}
  D da=d[0]*ax[0]+d[1]*ax[1],dl=d[0]*la[0]+d[1]*la[1],va=dv[0]*ax[0]+dv[1]*ax[1],vl=dv[0]*la[0]+dv[1]*la[1]; D cv=KCN*3e-4,T=TCF*e->T,kbt=fmin(lk(kb,T),ultbolt(e));
  D Fa=0,Fl=0,Fz=-KCN*d[2]-cv*dv[2];
  if(q->state==0&&BEAR&&q->type==0){ D cap=q->cap*kbt,sl=KCN*dl,sz=KCN*d[2],vv=sqrt(sl*sl+sz*sz); if(e->Nc>0){vv-=VSL*e->kcf;if(vv<0)vv=0;} Fl=-sl-cv*vl; if(vv>cap){q->state=2;event("column_connection",i,q->fl,x+a);continue;}
    D sa=KCN*(da-q->s[0]),at=sqrt(cap*cap-vv*vv)+qst(e->qs,lk(ky,e->T)); if(sa>at){q->s[0]+=(sa-at)/KCN;sa=at;if(q->s[0]>SLIPMAX){q->state=2;event("column_beam_pulled_out",i,q->fl,x+a);continue;}} Fa=-sa-cv*va; }
  else if(q->state==0){ Fa=-KCN*da-cv*va;Fl=-KCN*dl-cv*vl; D cap=q->cap*kbt;
    D sa=KCN*da,sl=KCN*dl,sz=KCN*d[2]; {D z=fabs(sa)-(sa<0?e->qs*lk(ky,e->T):qst(e->qs,lk(ky,e->T)));if(z<0)z=0;sa=sa<0?-z:z;} D dem=q->type==0?sqrt(sa*sa+sl*sl+sz*sz):sqrt(sa*sa+sl*sl); if(da<0&&q->type!=0&&fabs(sl)<cap)dem=fabs(sl); /* pushing into the column bears directly */
    if(dem>cap){ if(q->type==0){ if(da<0&&sqrt(sl*sl+sz*sz)<MUJ*-sa){q->state=3;event("column_bolts_jammed",i,q->fl,x+a);} else {q->state=2;event("column_connection",i,q->fl,x+a);continue;} } else {q->state=1;q->s[0]=da;q->s[1]=dl;event("seat_bolts",i,q->fl,x+a);} } }
  if(q->state==3){ D sa=KCN*da,st=KCN*sqrt(dl*dl+d[2]*d[2]); if(da>=0||st>MUJ*-sa){q->state=2;event("column_beam_dropped",i,q->fl,x+a);continue;} Fa=-sa-cv*va;Fl=-KCN*dl-cv*vl; }
  if(q->state==1){ if(Fz<0)Fz=0; /* seat holds up, does not hold down */
    if(Fz>q->cap*3*lk(ky,T)){q->state=2;event("seat_crushed",i,q->fl,x+a);continue;}
    D mu=SEATF*Fz+qst(e->qs,lk(ky,e->T)); D ea=da-q->s[0],el=dl-q->s[1],ff=KCN*sqrt(ea*ea+el*el); if(ff>mu){D r=mu/(ff+1e-9);q->s[0]=da-r*ea;q->s[1]=dl-r*el;ea*=r;el*=r;}
    Fa=-KCN*ea;Fl=-KCN*el; if(da<-.012)Fa+=-KCN*(da+.012)-(va<0?cv*va:0);
    if(q->type==2&&fabs(dl)>.02)Fl+=-KCN*(dl-(dl>0?.02:-.02))-cv*vl;
    if(da>q->ta||(q->type==1&&fabs(dl)>q->tl)||d[2]<-.5){q->state=2;event("walk_off",i,q->fl,x+a);continue;} }
  {D rv_[3]={0,0,0};D*Ra=R+9*q->c,*Rb=R+9*q->n; for(I k=0;k<3;k++){D u[3]={Ra[k],Ra[3+k],Ra[6+k]},w_[3]={Rb[k],Rb[3+k],Rb[6+k]},z[3];cr(u,w_,z);for(I m_=0;m_<3;m_++)rv_[m_]+=.5*z[m_];} for(I k=0;k<3;k++){D g=-KRT*rv_[k]-KRT*3e-4*(w[3*q->n+k]-w[3*q->c+k]);tq[b+k]+=g;tq[a+k]-=g;}}
  D F[3]={Fa*ax[0]+Fl*la[0],Fa*ax[1]+Fl*la[1],Fz}; for(I k=0;k<3;k++){f[b+k]+=F[k];f[a+k]-=F[k];} }}
/* contact between storeys */
static I*pi_,*pj_;static D*pc;static I NP,NPX; static D HC=.9,RC=2.1,KCT=2.5e7; static I *head,*nxt;
static void pairs(void){ if(NM<2)return; D lo[2]={1e9,1e9},hi[2]={-1e9,-1e9}; for(I i=0;i<NM;i++)for(I k=0;k<2;k++){D p=x[3*i+k]; if(p<lo[k])lo[k]=p;if(p>hi[k])hi[k]=p;}
 for(I k=0;k<2;k++){if(lo[k]<-150)lo[k]=-150;if(hi[k]>300)hi[k]=300;} I nx=(hi[0]-lo[0])/RC+2,ny=(hi[1]-lo[1])/RC+2; head=realloc(head,sizeof(I)*nx*ny); for(I i=0;i<nx*ny;i++)head[i]=-1;
 NP=0; for(I i=0;i<NM;i++){ if(nfl[i]<0)continue; I cx=(x[3*i]-lo[0])/RC,cy=(x[3*i+1]-lo[1])/RC; if(cx<0||cy<0||cx>=nx||cy>=ny)continue;
  for(I gx=cx-1;gx<=cx+1;gx++)for(I gy=cy-1;gy<=cy+1;gy++){ if(gx<0||gy<0||gx>=nx||gy>=ny)continue; for(I j=head[gx+nx*gy];j>=0;j=nxt[j]){ if(nfl[i]==nfl[j])continue; D dz=x[3*i+2]-x[3*j+2]; if(fabs(dz)>HC+1.3)continue;
    D dx=x[3*i]-x[3*j],dy=x[3*i+1]-x[3*j+1]; if(dx*dx+dy*dy>RC*RC)continue; I u=nfl[i]>nfl[j]?i:j,l=u==i?j:i; if(NP<NPX){pi_[NP]=u;pj_[NP]=l;pc[NP]=0;NP++;} } }
  nxt[i]=head[cx+nx*cy];head[cx+nx*cy]=i; } }
static void contact(void){ for(I p=0;p<NP;p++){I u=pi_[p],l=pj_[p]; D g=x[3*u+2]-x[3*l+2]-HC; if(g>=0)continue; if(g<-HC-1)continue; D dx=x[3*u]-x[3*l],dy=x[3*u+1]-x[3*l+1],r=1-(dx*dx+dy*dy)/(RC*RC); if(r<=0)continue;
   D rv=v[3*u+2]-v[3*l+2]; D F=-KCT*r*g*(rv>0?(rv<.5?1-2*rv:0):1.0); D Flim=6e6*r;if(F>Flim)F=Flim; f[3*u+2]+=F;f[3*l+2]-=F; D fr=.3*F; for(I k=0;k<2;k++){D s=v[3*u+k]-v[3*l+k]; D q=1e5*s; if(q>fr)q=fr;if(q<-fr)q=-fr; f[3*u+k]-=q;f[3*l+k]+=q;} }}

/* ---------- shell girder: Belytschko-Tsay quads, 5 layers, J2 plane stress on EN 1993-1-2 curves ---------- */
typedef struct{I n[4],zone,seg;D t,fy;double s[5][3],k[5],q[2],hg[5],eth,E;I dead;}Qd;
typedef struct{I a,b,grp,st;D oa[3],ob[3],cap,dmax,slot,ax[3],d0[3],p[3],kout;}Bo;
typedef struct{I c,id;D o[3],e[9],h[3],F[3];}Bx;
static Qd*Q;static Bo*B_;static Bx*X_;static I nQ=0,nB=0,nX=0,nSeg=0,nTj=0,nCn=0;static I*cnod;static float*TJ;static D*cthk; static const D LZ[5]={-.4530899,-.2692347,0,.2692347,.4530899},LW[5]={.1184634,.2393143,.2844444,.2393143,.1184634};
static D MUS=.3,KCB=3e8; static D segT[64][3];
static void loadshell(const char*fn){FILE*q=fopen(fn,"rb");if(!q){perror(fn);exit(1);}I h[8];RD(h,8,q);nQ=h[0];nB=h[1];nX=h[2];nSeg=h[3];nTj=h[4];nCn=h[5];Q=NEW(Qd,nQ);B_=NEW(Bo,nB);X_=NEW(Bx,nX);
 for(I i=0;i<nQ;i++){I a[6];D b[2];RD(a,6,q);RD(b,2,q);for(I k=0;k<4;k++)Q[i].n[k]=a[k];Q[i].zone=a[4];Q[i].seg=a[5];Q[i].t=b[0];Q[i].fy=b[1];Q[i].E=ES;}
 for(I i=0;i<nB;i++){I a[3];D b[13];RD(a,3,q);RD(b,13,q);Bo*o=B_+i;o->a=a[0];o->b=a[1];o->grp=a[2];for(I k=0;k<3;k++){o->oa[k]=b[k];o->ob[k]=b[3+k];o->ax[k]=b[6+k];}o->cap=b[9];o->dmax=b[10];o->slot=b[11];o->kout=b[12];}
 for(I i=0;i<nX;i++){I a[2];D b[15];RD(a,2,q);RD(b,15,q);X_[i].c=a[0];X_[i].id=a[1];for(I k=0;k<3;k++){X_[i].o[k]=b[k];X_[i].h[k]=b[12+k];}for(I k=0;k<9;k++)X_[i].e[k]=b[3+k];}
 cnod=NEW(I,nCn);cthk=NEW(D,nCn);RD(cnod,nCn,q);RD(cthk,nCn,q);TJ=NEW(float,(size_t)nTj*nSeg*3);RD(TJ,(size_t)nTj*nSeg*3,q);fclose(q);for(I i=0;i<nSeg;i++)for(I k=0;k<3;k++)segT[i][k]=20;}
static D sigy(D fy,D kp,D T){D F=fy*lk(ky,T),P=fy*lk(kpt,T);if(kp<.02){D u=1-kp/.02;return P+(F-P)*sqrt(1-u*u);}D kh=T<300?.25:T<400?.25*(400-T)/100:0,h=(kp-.02)/.04;return F*(1+kh*(h>1?1:h));}
static void shells(D dt){ static const D hv[4]={1,-1,1,-1},nu=.3;
 for(I i=0;i<nQ;i++){Qd*q=Q+i;if(q->dead)continue;const I*n=q->n;const D*X1=x+3*n[0],*X2=x+3*n[1],*X3=x+3*n[2],*X4=x+3*n[3];D a[3],b[3],e1[3],e2[3],e3[3];for(I k=0;k<3;k++){a[k]=X3[k]-X1[k];b[k]=X4[k]-X2[k];e1[k]=X2[k]-X1[k];}
  cr(a,b,e3);D nn=sqrt(dot(e3,e3)),A=.5*nn;for(I k=0;k<3;k++)e3[k]/=nn;D p=dot(e1,e3);for(I k=0;k<3;k++)e1[k]-=p*e3[k];p=sqrt(dot(e1,e1));for(I k=0;k<3;k++)e1[k]/=p;cr(e3,e1,e2);
  D xl[4],yl[4],V[4][3],O[4][2];for(I j=0;j<4;j++){D d[3];for(I k=0;k<3;k++)d[k]=x[3*n[j]+k]-X1[k];xl[j]=dot(d,e1);yl[j]=dot(d,e2);const D*vv=v+3*n[j],*ww=w+3*n[j];V[j][0]=dot(vv,e1);V[j][1]=dot(vv,e2);V[j][2]=dot(vv,e3);O[j][0]=dot(ww,e1);O[j][1]=dot(ww,e2);}
  D bx[4]={.5*(yl[1]-yl[3]),.5*(yl[2]-yl[0]),0,0},by[4]={.5*(xl[3]-xl[1]),.5*(xl[0]-xl[2]),0,0};bx[2]=-bx[0];bx[3]=-bx[1];by[2]=-by[0];by[3]=-by[1];
  D dx=0,dy=0,dxy=0,kx=0,ky_=0,kxy=0,gx=0,gy=0;for(I j=0;j<4;j++){dx+=bx[j]*V[j][0];dy+=by[j]*V[j][1];dxy+=by[j]*V[j][0]+bx[j]*V[j][1];kx+=bx[j]*O[j][1];ky_-=by[j]*O[j][0];kxy+=by[j]*O[j][1]-bx[j]*O[j][0];gx+=bx[j]*V[j][2]+.25*A*O[j][1];gy+=by[j]*V[j][2]-.25*A*O[j][0];}
  D c=dt/A;dx*=c;dy*=c;dxy*=c;kx*=c;ky_*=c;kxy*=c;gx*=c;gy*=c;
  D T=segT[q->seg][q->zone>2?1:q->zone],E_=ES*lk(ke,T),et=T>20.5?eth(T):0,det=et-q->eth,sc=E_/q->E;q->eth=et;q->E=E_;dx-=det;dy-=det; D C=E_/(1-nu*nu),Gm=E_/2.6,N[3]={0,0,0},M[3]={0,0,0};
  D kmin=9; for(I l=0;l<5;l++){D z=LZ[l]*q->t,ex=dx+z*kx,ey=dy+z*ky_,exy=dxy+z*kxy;double*s=q->s[l];s[0]=s[0]*sc+C*(ex+nu*ey);s[1]=s[1]*sc+C*(ey+nu*ex);s[2]=s[2]*sc+Gm*exy;
   D se=sqrt(s[0]*s[0]+s[1]*s[1]-s[0]*s[1]+3*s[2]*s[2]),sy=sigy(q->fy,q->k[l],T);if(se>sy){q->k[l]+=(se-sy)/(3*Gm);D r=sy/se;s[0]*=r;s[1]*=r;s[2]*=r;} if(q->k[l]<kmin)kmin=q->k[l]; D wt=LW[l]*q->t;for(I k=0;k<3;k++){N[k]+=wt*s[k];M[k]+=wt*z*s[k];}}
  if(kmin>.30){q->dead=1;event("shell_torn",i,q->zone,X1);continue;}
  D ks=5./6*Gm*q->t;q->q[0]=q->q[0]*sc+ks*gx;q->q[1]=q->q[1]*sc+ks*gy;D Qy_=.577*q->fy*lk(ky,T)*q->t,qm=sqrt(q->q[0]*q->q[0]+q->q[1]*q->q[1]);if(qm>Qy_){q->q[0]*=Qy_/qm;q->q[1]*=Qy_/qm;}
  D hx=0,hy=0;for(I j=0;j<4;j++){hx+=hv[j]*xl[j];hy+=hv[j]*yl[j];}D g[4],BB=0;for(I j=0;j<4;j++){g[j]=hv[j]-(bx[j]*hx+by[j]*hy)/A;BB+=bx[j]*bx[j]+by[j]*by[j];}
  D qh[5]={0,0,0,0,0};for(I j=0;j<4;j++){qh[0]+=g[j]*V[j][0];qh[1]+=g[j]*V[j][1];qh[2]+=g[j]*V[j][2];qh[3]+=g[j]*O[j][0];qh[4]+=g[j]*O[j][1];} D t3=q->t*q->t*q->t,Kh[5]={.05/8*E_*q->t*BB/A,.05/8*E_*q->t*BB/A,.05/12*Gm*t3*BB/(A*A)*5./6,.05/192*E_*t3*BB/A,.05/192*E_*t3*BB/A};
  for(I k=0;k<5;k++)q->hg[k]=q->hg[k]*sc+Kh[k]*qh[k]*dt; {D lm=.1*q->fy*lk(ky,T)*q->t*sqrt(A);for(I k=0;k<2;k++){if(q->hg[k]>lm)q->hg[k]=lm;if(q->hg[k]<-lm)q->hg[k]=-lm;}}
  for(I j=0;j<4;j++){D fx=bx[j]*N[0]+by[j]*N[2]+g[j]*q->hg[0],fy_=by[j]*N[1]+bx[j]*N[2]+g[j]*q->hg[1],fz=bx[j]*q->q[0]+by[j]*q->q[1]+g[j]*q->hg[2],mx=-by[j]*M[1]-bx[j]*M[2]-.25*A*q->q[1]+g[j]*q->hg[3],my=bx[j]*M[0]+by[j]*M[2]+.25*A*q->q[0]+g[j]*q->hg[4];
   D*F=f+3*n[j],*TQ=tq+3*n[j];D wd=dot(w+3*n[j],e3)*20.;for(I k=0;k<3;k++){F[k]-=fx*e1[k]+fy_*e2[k]+fz*e3[k];TQ[k]-=mx*e1[k]+my*e2[k]+wd*e3[k];}} } }
static void bolts(void){ for(I i=0;i<nB;i++){Bo*q=B_+i;if(q->st)continue;D ra[3],rb[3],ax[3],d[3],dv[3],va[3],vb[3];rot(R+9*q->a,q->oa,ra);rot(R+9*q->b,q->ob,rb);rot(R+9*q->a,q->ax,ax);cr(w+3*q->a,ra,va);cr(w+3*q->b,rb,vb);
  D l0[3];rot(R+9*q->a,q->d0,l0);for(I k=0;k<3;k++){d[k]=x[3*q->b+k]+rb[k]-x[3*q->a+k]-ra[k]-l0[k];dv[k]=v[3*q->b+k]+vb[k]-v[3*q->a+k]-va[k];}
  D pl[3];rot(R+9*q->a,q->p,pl);D o=dot(d,ax),ov=dot(dv,ax),t[3],tv[3];for(I k=0;k<3;k++){t[k]=d[k]-o*ax[k]-pl[k];tv[k]=dv[k]-ov*ax[k];} D n=sqrt(dot(t,t)),e=n>q->slot?n-q->slot:0,Fs=KCB*e; D Tm=segT[0][0]; Tm=.75*Tm; D cap=q->cap*lk(kb,Tm);
  if(Fs>cap){D dp=(Fs-cap)/KCB,u[3]; for(I k=0;k<3;k++)u[k]=pl[k]+dp*t[k]/n; const D*r=R+9*q->a; for(I k=0;k<3;k++)q->p[k]=r[k]*u[0]+r[3+k]*u[1]+r[6+k]*u[2]; Fs=cap; if(sqrt(dot(u,u))>q->dmax){q->st=1;char nm[32];snprintf(nm,32,"bolt_group%d",q->grp);event(nm,i,q->grp,x+3*q->a);continue;}}
  D Fo=q->kout*o,co=.3*cap;if(Fo>co)Fo=co;if(Fo<-co)Fo=-co; D F[3],m_[3];for(I k=0;k<3;k++)F[k]=(n>1e-9?Fs*t[k]/n:0)+(e>0?KCB*2e-5*tv[k]:0)+(Fo+q->kout*2e-5*ov)*ax[k];
  for(I k=0;k<3;k++){f[3*q->a+k]+=F[k];f[3*q->b+k]-=F[k];} cr(ra,F,m_);for(I k=0;k<3;k++)tq[3*q->a+k]+=m_[k];cr(rb,F,m_);for(I k=0;k<3;k++)tq[3*q->b+k]-=m_[k]; } }
static void boxes(void){ for(I b=0;b<nX;b++){Bx*q=X_+b;D o[3],e[3][3];rot(R+9*q->c,q->o,o);for(I k=0;k<3;k++)rot(R+9*q->c,q->e+3*k,e[k]);const D*xc=x+3*q->c;q->F[0]=q->F[1]=q->F[2]=0;
  for(I i=0;i<nCn;i++){I n=cnod[i];D d[3];for(I k=0;k<3;k++)d[k]=x[3*n+k]-xc[k]-o[k];D u[3],pn=1e9;I ax=-1;D hz=cthk[i];for(I k=0;k<3;k++){u[k]=dot(d,e[k]);D hh=q->h[k]+(k==2?hz:0),p=hh-fabs(u[k]);if(p<=0){ax=-1;pn=-1;break;}D pr=p*(k==2?1:1);if(pr<pn){pn=pr;ax=k;}} if(ax<0||pn<=0)continue;
   D sg=u[ax]>0?1:-1,N[3];for(I k=0;k<3;k++)N[k]=sg*e[ax][k];D vr[3],rc[3],vc[3];for(I k=0;k<3;k++)rc[k]=x[3*n+k]-xc[k];cr(w+3*q->c,rc,vc);for(I k=0;k<3;k++)vr[k]=v[3*n+k]-v[3*q->c+k]-vc[k];D vn=dot(vr,N),Fn=KCB*pn-KCB*2e-5*vn;if(Fn<0)Fn=0;if(Fn>2e6)Fn=2e6;
   D vt[3];for(I k=0;k<3;k++)vt[k]=vr[k]-vn*N[k];D s=sqrt(dot(vt,vt)),Ft=1e5*s;if(Ft>MUS*Fn)Ft=MUS*Fn;D F[3];for(I k=0;k<3;k++)F[k]=Fn*N[k]-(s>1e-12?Ft*vt[k]/s:0);D m_[3];cr(rc,F,m_);for(I k=0;k<3;k++){f[3*n+k]+=F[k];f[3*q->c+k]-=F[k];tq[3*q->c+k]-=m_[k];} q->F[ax]+=Fn*sg; } } }
/* prescribed motion of the fixed column ends (from the whole-building run) */
static I nPm=0,nTm=0;static I*pmn;static float*PM;
int main(int ac,char**av){ /* mesh case outprefix [t_end] */
 ky=NEW(D,1200);ke=NEW(D,1200);kb=NEW(D,1200);kc=NEW(D,1200);kpt=NEW(D,1200);kec=NEW(D,1200); for(I i=0;i<1200;i++){ky[i]=tab(TT,KY,12,i);ke[i]=tab(TT,KE,12,i);kb[i]=tab(TT,KB,12,i);kc[i]=tab(TT,KCc,12,i);kpt[i]=tab(TT,KP,12,i);kec[i]=tab(TT,KEC,12,i);}
 FILE*q=fopen(av[1],"rb"); I h[8];RD(h,8,q);N=h[0];NE=h[1];NS=h[2];NC=h[3];NM=h[4];NFL=h[5];
 X0=NEW(D,3*N);x=NEW(D,3*N);v=NEW(D,3*N);f=NEW(D,3*N);w=NEW(D,3*N);tq=NEW(D,3*N);R=NEW(D,9*N);m=NEW(D,N);mw=NEW(D,N);Jr=NEW(D,N);W=NEW(D,N);fixd=NEW(I,N);nfl=NEW(I,N);nxt=NEW(I,N);
 E=NEW(El,NE);S=NEW(Sp,NS);C=NEW(Cn,NC); RD(X0,3*N,q);RD(W,N,q);RD(fixd,N,q);RD(nfl,N,q);
 for(I i=0;i<NE;i++){I a[6];D b[18];RD(a,6,q);RD(b,18,q);El*e=E+i;e->a=a[0];e->b=a[1];e->role=a[2];e->fl=a[3];e->rig[0]=a[4];e->rig[1]=a[5];e->A=b[0];e->Iz=b[1];e->Iy=b[2];e->Jt=b[3];e->Wz=b[4];e->Wy=b[5];e->lam=b[6];e->fy=b[7];e->cap[0]=b[8];e->cap[1]=b[9];for(I k=0;k<3;k++)e->e2[k]=b[10+k];e->T=20;e->qs=0;e->As=b[13];e->Nc=b[14];e->yc=b[15];e->weld[0]=b[16];e->weld[1]=b[17];e->Tz[0]=e->Tz[1]=e->Tz[2]=e->Tc=e->Tmax=20;e->el=1;fibgeom(e);
  D c[3];for(I k=0;k<3;k++)c[k]=X0[3*e->b+k]-X0[3*e->a+k];e->L=sqrt(dot(c,c));for(I k=0;k<3;k++)e->e1[k]=c[k]/e->L; cr(e->e1,e->e2,e->e3);}
 for(I i=0;i<NS;i++){I a[3];D b[7];RD(a,3,q);RD(b,7,q);Sp*s=S+i;s->a=a[0];s->b=a[1];s->c=a[2];D n=sqrt(b[0]*b[0]+b[1]*b[1]);s->rib[0]=b[0]/n;s->rib[1]=b[1]/n;s->t=b[2];s->mesh=b[3];s->deck=b[4];s->wu=fabs(b[5]);s->hot=b[5]<0;s->fc=.85*b[6];s->Ec=ECS*sqrt(b[6]/24e6);s->ft=KFT*.33e3*sqrt(b[6]);s->Tm=s->Tth=20;
  D u0=X0[3*a[1]]-X0[3*a[0]],u1=X0[3*a[1]+1]-X0[3*a[0]+1],w0=X0[3*a[2]]-X0[3*a[0]],w1=X0[3*a[2]+1]-X0[3*a[0]+1],dt_=u0*w1-u1*w0; s->A0=.5*fabs(dt_);s->h=sqrt(2*s->A0); s->Bi[0]=w1/dt_;s->Bi[1]=-w0/dt_;s->Bi[2]=-u1/dt_;s->Bi[3]=u0/dt_; s->Tc=s->Td=20;tempt(s);}
 for(I i=0;i<NC;i++){I a[5];D b[3];RD(a,5,q);RD(b,3,q);Cn*c=C+i;c->c=a[0];c->n=a[1];c->e=a[2];c->type=a[3];c->fl=a[4];c->cap=b[0];c->ta=b[1];c->tl=b[2];} fclose(q);hinges();if(getenv("BND"))BND=atof(getenv("BND"));
 /* case: header doubles then temperature table then members removed */
 q=fopen(av[2],"rb"); D P[28];RD(P,28,q); if(P[24]>=0)FLB=P[24]; if(P[25]>0)KFT=P[25]; I g[6];RD(g,6,q); I nT=g[0],nHE=g[1],nHS=g[2],nRem=g[3],nMon=g[4]; I*he=NEW(I,nHE),*hs=NEW(I,nHS),*rem=NEW(I,nRem),*mon=NEW(I,nMon); RD(he,nHE,q);RD(hs,nHS,q);RD(rem,nRem,q);RD(mon,nMon,q);
 float*TE=NEW(float,(size_t)nT*nHE*4),*TS=NEW(float,(size_t)nT*nHS*5); RD(TE,(size_t)nT*nHE*4,q);RD(TS,(size_t)nT*nHS*5,q); D*remt=NEW(D,nRem);RD(remt,nRem,q); fclose(q);
 D dt=P[0],conn=P[1],seat=P[2],fyf=P[3],loadf=P[4],slabf=P[5],fmin=P[6],rate=P[7],tHeat=P[8],tEnd=P[9],dynmax=P[10],aG=P[11],aH=P[12],aD=P[13],outdt=P[14]; if(P[15]>0)HR=P[15]; I nofail=P[16]; SLF=slabf; D dTs=P[17];/*minutes between temps*/ I forcedyn=P[18]; if(P[19]>0)KCT=P[19]; D grd=P[20]; D aRel=P[21]; BEAR=P[22];
 for(I i=0;i<NE;i++){E[i].fy*=fyf;E[i].cap[0]*=conn;E[i].cap[1]*=conn;if(nofail){E[i].cap[0]=E[i].cap[1]=0;E[i].fy*=100;}}
 for(I i=0;i<NC;i++){C[i].cap*=conn*(nofail?1e3:1);if(C[i].type!=3)C[i].ta*=seat;else C[i].cap/=conn;C[i].tl*=seat;}  for(I i=0;i<NE;i++){if(P[23]>0){E[i].weld[0]*=P[23];E[i].weld[1]*=P[23];}tempz(E+i);} for(I i=0;i<NE;i++)for(I e=0;e<2;e++)E[i].jc[e]=E[i].cap[e]; for(I i=0;i<NC;i++)if(C[i].type!=3){El*e=E+C[i].e;e->jc[e->a==C[i].n?0:1]=C[i].cap;} if(getenv("FLB"))FLB=atof(getenv("FLB")); if(getenv("JON"))JON=atof(getenv("JON")); for(I i=0;i<nHS;i++)S[hs[i]].hot=1;
 if(getenv("SHELL_"))loadshell(getenv("SHELL_")); if(getenv("MUS"))MUS=atof(getenv("MUS"));
 if(getenv("MOVE_")){FILE*z=fopen(getenv("MOVE_"),"rb");I h2[2];RD(h2,2,z);nPm=h2[0];nTm=h2[1];pmn=NEW(I,nPm);PM=NEW(float,(size_t)nPm*nTm*3);RD(pmn,nPm,z);RD(PM,(size_t)nPm*nTm*3,z);fclose(z);}
 for(I i=0;i<3*N;i++)x[i]=X0[i]; for(I i=0;i<N;i++){R[9*i]=R[9*i+4]=R[9*i+8]=1;W[i]*=loadf;m[i]=W[i]/9.81;}
 D*KS=NEW(D,N),*KR=NEW(D,N),*K3=NEW(D,3*N); for(I i=0;i<NE;i++){El*e=E+i;D k=ES*e->A/e->L,Im=e->Iz>e->Iy?e->Iz:e->Iy; if(e->Nc>0){D ac=e->Nc/.0015/ES;Im+=ac*e->yc*e->yc*1.3;k=ES*(e->A+ac)/e->L;} D b=12*ES*Im/pow(e->L,3);I n[2]={e->a,e->b};for(I j=0;j<2;j++){for(I c=0;c<3;c++){D s1=fabs(e->e1[c])*(fabs(e->e1[0])+fabs(e->e1[1])+fabs(e->e1[2]));K3[3*n[j]+c]+=k*s1+3*b*(1-e->e1[c]*e->e1[c]);}KR[n[j]]+=6*ES*Im/e->L+3*ES*Im/e->L;}}
 for(I i=0;i<NS;i++){Sp*s=S+i;D k=s->Ec*s->t*s->A0,*b=s->Bi,g[3]={(b[0]+b[2])*(b[0]+b[2])+(b[1]+b[3])*(b[1]+b[3]),b[0]*b[0]+b[1]*b[1],b[2]*b[2]+b[3]*b[3]};I n[3]={s->a,s->b,s->c};for(I j=0;j<3;j++)for(I c=0;c<2;c++)K3[3*n[j]+c]+=k*g[j];} for(I i=0;i<NC;i++){for(I c=0;c<3;c++){K3[3*C[i].c+c]+=KCN;K3[3*C[i].n+c]+=KCN;} if(C[i].type!=3){KR[C[i].c]+=KRT;KR[C[i].n]+=KRT;}} for(I i=0;i<N;i++)for(I c=0;c<3;c++)if(K3[3*i+c]>KS[i])KS[i]=K3[3*i+c];
 for(I i=0;i<nQ;i++)for(I j=0;j<4;j++){I a=Q[i].n[j];D k=1.4*ES*Q[i].t;for(I c=0;c<3;c++)K3[3*a+c]=0;KS[a]+=k;D l=0;for(I c=0;c<3;c++){D u=X0[3*Q[i].n[(j+2)%4]+c]-X0[3*a+c];l+=u*u;}KR[a]+=k*(l/12+Q[i].t*Q[i].t/2);}
 for(I i=0;i<nB;i++){Bo*o=B_+i;for(I k=0;k<3;k++)o->d0[k]=X0[3*o->b+k]+o->ob[k]-X0[3*o->a+k]-o->oa[k];KS[o->a]+=KCB;KS[o->b]+=KCB;KR[o->a]+=KCB*dot(o->oa,o->oa);KR[o->b]+=KCB*dot(o->ob,o->ob);} for(I i=0;i<nCn;i++)KS[cnod[i]]+=KCB;
 for(I i=0;i<nX;i++){KS[X_[i].c]+=30*KCB;KR[X_[i].c]+=30*KCB;}
 D m0=0,m1=0; for(I i=0;i<N;i++){m0+=m[i];D mn=KS[i]*dt*dt/2*1.5;if(mn>m[i])m[i]=mn;{D mm=nQ?(nfl[i]==-2?.05:20):200;if(m[i]<mm)m[i]=mm;}m1+=m[i];Jr[i]=KR[i]*dt*dt/2*2.4;{D jm=nQ?(nfl[i]==-2?1e-4:5):200;if(Jr[i]<jm)Jr[i]=jm;}}
 fprintf(stderr,"N %d E %d S %d C %d mass %.0f t, scaled +%.2f%%\n",N,NE,NS,NC,m0/1e3,100*(m1/m0-1));
 NPX=1500000;pi_=NEW(I,NPX);pj_=NEW(I,NPX);pc=NEW(D,NPX);
 char fn[512];snprintf(fn,512,"%s.ckpt",av[3]);FILE*zt=fopen(fn,"rb");I resume=zt!=0;if(zt)fclose(zt);const char*md=resume?"a":"w";
 snprintf(fn,512,"%s.events.csv",av[3]);ev=fopen(fn,md);if(!resume)fprintf(ev,"t,fire_min,kind,id,level,x,y,z\n"); snprintf(fn,512,"%s.hist.csv",av[3]);FILE*hi=fopen(fn,md); FILE*fj=0,*fs=0;if(nQ){snprintf(fn,512,"%s.j.csv",av[3]);fj=fopen(fn,md);snprintf(fn,512,"%s.shell.bin",av[3]);fs=fopen(fn,resume?"ab":"wb");}
 snprintf(fn,512,"%s.frames.bin",av[3]);FILE*fr=fopen(fn,resume?"ab":"wb");
 if(!resume){fprintf(hi,"t,phase,fire_min,ke_MJ,nfast,react_MN,pe_MJ");for(I i=0;i<nMon;i++)fprintf(hi,",m%d",i);fprintf(hi,"\n");}
 I phase=0;long st=0;D nexto=0,nexth=0,tph=0,calm=0; D fm=fmin; I hot=0; D nextT=0; long ns=(long)(tEnd/dt); I lastdyn=0; D fend=fmin+(nT-1)*dTs; I remDone=0; I ndyn=0; D nxj=0,nxs=0; I skp=(I)(.01/dt);if(skp<20)skp=20;
 /* checkpoint / resume (WALL seconds in env) */
 D wall=getenv("WALL")?atof(getenv("WALL")):0; time_t w0=time(0); char ck[512];snprintf(ck,512,"%s.ckpt",av[3]); long st0=0;
#define IO(op,F) op(x,8,3*N,F);op(v,8,3*N,F);op(w,8,3*N,F);op(R,8,9*N,F);op(E,sizeof(El),NE,F);op(S,sizeof(Sp),NS,F);op(G,sizeof(Hg),NG,F);op(C,sizeof(Cn),NC,F);op(&phase,4,1,F);op(&nexto,8,1,F);op(&nexth,8,1,F);op(&tph,8,1,F);op(&calm,8,1,F);op(&fm,8,1,F);op(&nextT,8,1,F);op(&remDone,4,1,F);op(&ndyn,4,1,F);if(nQ){op(Q,sizeof(Qd),nQ,F);op(B_,sizeof(Bo),nB,F);op(segT,8,192,F);op(&nxj,8,1,F);op(&nxs,8,1,F);}
 if(resume){FILE*z=fopen(ck,"rb");size_t rr=fread(&st0,8,1,z);(void)!rr;IO((void)!fread,z);fclose(z);pairs();}
 for(st=st0;st<=ns;st++){ D t=st*dt;
  if(wall>0&&st%200==0&&time(0)-w0>wall){FILE*z=fopen(ck,"wb");fwrite(&st,8,1,z);IO(fwrite,z);fclose(z);fclose(hi);fclose(fr);fclose(ev);if(fj){fclose(fj);fclose(fs);}fprintf(stderr,"CHECKPOINT t %.2f fire %.1f phase %d\n",t,fm,phase);return 9;} tnow=t;fireclock=fm; D gr=t<2.5?(t/2.5)*(t/2.5)*(3-2*t/2.5):1;
  memset(f,0,sizeof(D)*3*N);memset(tq,0,sizeof(D)*3*N);
  if(phase==0&&t>=tHeat){phase=forcedyn?2:1;tph=t;}
  if(phase>0&&!remDone){remDone=1;for(I i=0;i<nRem;i++){if(t-tHeat>=remt[i]){if(!E[rem[i]].dead){E[rem[i]].dead=1;}}else remDone=0;}}
  if(phase==1){fm+=rate*dt; if(fm>fend)fm=fend;}
  if(phase>=1&&t>=nextT&&nT>1&&phase!=2){ nextT=t+.01; D u=(fm-fmin)/dTs;I k=(I)u;if(k>nT-2)k=nT-2;D r=u-k; for(I i=0;i<nHE;i++){El*e=E+he[i];float*p=TE+4*((size_t)k*nHE+i),*p2=TE+4*((size_t)(k+1)*nHE+i);for(I c=0;c<3;c++)e->Tz[c]=p[c]*(1-r)+p2[c]*r;e->Tc=p[3]*(1-r)+p2[3]*r;tempz(e);} if(nQ&&nTj>1)for(I i=0;i<nSeg;i++)for(I c=0;c<3;c++)segT[i][c]=TJ[((size_t)k*nSeg+i)*3+c]*(1-r)+TJ[((size_t)(k+1)*nSeg+i)*3+c]*r;
   if(nPm){I k2=k>nTm-2?nTm-2:k;for(I i=0;i<nPm;i++)for(I c=0;c<3;c++){D tg=PM[((size_t)k2*nPm+i)*3+c]*(1-r)+PM[((size_t)(k2+1)*nPm+i)*3+c]*r;v[3*pmn[i]+c]=(X0[3*pmn[i]+c]+tg-x[3*pmn[i]+c])/.01;}}
   for(I i=0;i<nHS;i++){Sp*s=S+hs[i];float*p=TS+5*((size_t)k*nHS+i),*p2=TS+5*((size_t)(k+1)*nHS+i);s->Tc=p[0]*(1-r)+p2[0]*r;s->Td=p[1]*(1-r)+p2[1]*r;s->dT=p[2]*(1-r)+p2[2]*r;s->Tm=p[3]*(1-r)+p2[3]*r;s->Tth=p[4]*(1-r)+p2[4]*r;tempt(s);} }
  elements();slabs();conns(); if(st%skp==0&&phase>0)pairs(); if(nQ){shells(dt);bolts();boxes();} if(phase>0)contact();
  D al=phase==0?aG:phase==1?aH:aD; D Rz=0; I fast=0; D pe=0; D ke_=0; I want=(t>=nexth);
  for(I i=0;i<N;i++){ I k3=3*i; if(fixd[i]){Rz-=f[k3+2];Rz+=W[i]*gr; if(nPm&&phase==1)for(I k=0;k<3;k++)x[k3+k]+=v[k3+k]*dt; continue;} f[k3+2]-=W[i]*gr; if(x[k3+2]<grd){f[k3+2]+=2e7*(grd-x[k3+2])*(v[k3+2]>0?(v[k3+2]<.5?1-2*v[k3+2]:0):1);for(I k=0;k<2;k++)v[k3+k]*=.98;}
   D im=dt/m[i],dm=1/(1+al*dt*.5),dp=1-al*dt*.5; D s2=0; for(I k=0;k<3;k++){v[k3+k]=(v[k3+k]*dp+f[k3+k]*im)*dm;x[k3+k]+=v[k3+k]*dt;s2+=v[k3+k]*v[k3+k];}
   if(!(s2<4e4)){ if(s2!=s2){fprintf(stderr,"NaN at node %d t %.3f\n",i,t);return 3;} D sc=200/sqrt(s2);for(I k=0;k<3;k++)v[k3+k]*=sc; }
   if(s2>9&&i<NM)fast++; if(want){ke_+=.5*m[i]*s2;pe+=W[i]*(X0[k3+2]-x[k3+2]);}
   D ij=dt/Jr[i],a2=al+aRel; D th2=0,dth[3]; for(I k=0;k<3;k++){w[k3+k]=(w[k3+k]*(1-a2*dt*.5)+tq[k3+k]*ij)/(1+a2*dt*.5); if(w[k3+k]>40)w[k3+k]=40;if(w[k3+k]<-40)w[k3+k]=-40; dth[k]=w[k3+k]*dt;th2+=dth[k]*dth[k];}
   if(th2>1e-24){ D*r=R+9*i; /* second-order rotation update, renormalised */ for(I c=0;c<3;c++){D u[3]={r[c],r[3+c],r[6+c]},p[3],pp[3];cr(dth,u,p);cr(dth,p,pp);for(I k=0;k<3;k++)r[3*k+c]=u[k]+p[k]+.5*pp[k];} if(((st+i)&63)==0){D c0[3]={r[0],r[3],r[6]},c1[3]={r[1],r[4],r[7]},c2[3];D n=sqrt(dot(c0,c0));for(I k=0;k<3;k++)c0[k]/=n;n=dot(c0,c1);for(I k=0;k<3;k++)c1[k]-=n*c0[k];n=sqrt(dot(c1,c1));for(I k=0;k<3;k++)c1[k]/=n;cr(c0,c1,c2);for(I k=0;k<3;k++){r[3*k]=c0[k];r[3*k+1]=c1[k];r[3*k+2]=c2[k];}} } }
  if(phase==0&&nofail==0&&0)break;
  if(phase==1&&fast>25&&!nofail&&!nQ){phase=2;tph=t;calm=0;ndyn++;fprintf(stderr,"  t %.2f fire %.1f min: falling mass, switching to free dynamics\n",t,fm);event("dynamic_start",0,-1,x);}
  else if(phase==2&&!forcedyn){ if(fast<12)calm+=dt;else calm=0; if(calm>.8){phase=1;tph=t;event("arrested",0,-1,x);fprintf(stderr,"  t %.2f arrested\n",t);} }
  if(want){nexth+=.05;fprintf(hi,"%.3f,%d,%.2f,%.4g,%d,%.3f,%.5g",t,phase,fm,ke_/1e6,fast,Rz/1e6,pe/1e6);for(I i=0;i<nMon;i++)fprintf(hi,",%.4f",x[3*mon[i]+2]-X0[3*mon[i]+2]);fprintf(hi,"\n");}
  if(nQ&&t>=nxj){nxj+=.01; fprintf(fj,"%.3f,%.2f,%.0f,%.0f,%.0f",t,fm,segT[0][0],segT[0][1],segT[nSeg-1][0]); for(I b=0;b<nX;b++)fprintf(fj,",%.0f,%.0f,%.0f",X_[b].F[0]/1e3,X_[b].F[1]/1e3,X_[b].F[2]/1e3); I c0=X_[0].c; for(I j=0;j<6;j++){I n=cnod[j];for(I k=0;k<3;k++)fprintf(fj,",%.5f",x[3*n+k]-X0[3*n+k]-(x[3*(j<3?c0:X_[nX-1].c)+k]-X0[3*(j<3?c0:X_[nX-1].c)+k]));} I al=0;for(I b=0;b<nB;b++)al+=!B_[b].st;fprintf(fj,",%d\n",al);}
  if(nQ&&t>=nxs){nxs+=.04;float hd2[4]={t,fm,phase,segT[0][0]};fwrite(hd2,4,4,fs);static float*sb2=0;if(!sb2)sb2=NEW(float,3*N);for(I i=0;i<3*N;i++)sb2[i]=x[i]-X0[i];fwrite(sb2,4,3*N,fs);}
  if(t>=nexto&&outdt>0){ nexto+=phase==2?outdt:4*outdt; float hd[4]={t,fm,phase,0};fwrite(hd,4,4,fr); static short*sb=0;if(!sb)sb=NEW(short,3*NM);for(I i=0;i<3*NM;i++){D u=(x[i]-X0[i])*100;sb[i]=u>32767?32767:u<-32767?-32767:(short)lrint(u);}fwrite(sb,2,3*NM,fr); static unsigned char*eb=0;if(!eb)eb=NEW(unsigned char,NE);for(I i=0;i<NE;i++)eb[i]=E[i].dead?255:(E[i].pb>0?200:0)+0;fwrite(eb,1,NE,fr);}
  if(phase==1&&fm>=fend&&t-tph>3)break; if(phase==2&&t-tph>dynmax){D a=0;for(I i=0;i<nMon;i++)a+=x[3*mon[i]+2]-X0[3*mon[i]+2]; if(forcedyn||!nMon||a/nMon<-15)break; phase=1;tph=t;calm=0;event("still_settling",0,-1,x);}
  if(want&&phase==2){D a=0;for(I i=0;i<nMon;i++)a+=x[3*mon[i]+2]-X0[3*mon[i]+2]; if(nMon&&a/nMon<-135)break;}
 }
 remove(ck); snprintf(fn,512,"%s.state.bin",av[3]);q=fopen(fn,"wb");fwrite(x,8,3*N,q);for(I i=0;i<NE;i++){D o[5]={E[i].N,E[i].N/(E[i].fy*E[i].A),E[i].dead,E[i].pb,E[i].T};fwrite(o,8,5,q);}fclose(q);
 fclose(hi);fclose(fr);fclose(ev);fprintf(stderr,"done t %.2f fire %.1f\n",tnow,fm);return 0;}
