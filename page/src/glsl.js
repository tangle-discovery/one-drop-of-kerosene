// Shader text for stage.js. Lengths in metres, temperatures in kelvin, y up along the engine axis, throat at y = 0.
export const NOISE = `
uniform highp sampler3D N3;uniform sampler2D WT;uniform float zex,rex,uPw,uFl,uGr,uLamp;uniform vec3 uFC;
vec4 nz(vec3 p){return texture(N3,p);}
vec3 bb(float T){return exp(vec3(25.43,26.41,28.25)-vec3(22950.,27657.,37145.)/max(T,300.));}   // Planck through the CIE eye, fitted, cd/m2
vec4 wal(float y){return texture2D(WT,vec2((y-zex)/(1.1-zex),.5));}                               // x: hot-face K/1000 at full thrust, y: inner radius
`;
// The flame as a light: four stations down its axis, cut off by the lip of the bell, plus what the stand throws back.
export const FLAME = `
vec3 flameLit(vec3 P,vec3 N,vec3 V,vec3 dif,vec3 F0,float a,float open){
  float pw=uPw+uGr*.10;if(pw<.002)return vec3(0.);float rp=length(P.xz);vec3 E=vec3(0.),S=vec3(0.);vec2 u=P.xz/max(rp,.05);
  
#ifdef LITE
  for(int i=0;i<2;i++){float y=i==0?-7.6:-12.8,w=i==0?1.2:3.;
#else
  for(int i=0;i<4;i++){float y=i==0?-5.6:i==1?-8.4:i==2?-11.:-16.,w=i==0?.35:i==1?.9:i==2?1.5:1.7;
#endif
vec3 q=vec3(u*min(1.4,rp*.5),y).xzy,L=q-P;float d2=dot(L,L),vis=1.;L/=sqrt(d2);
    if(P.y>zex&&open<.5){float k=(zex-P.y)/(q.y-P.y);vis=smoothstep(rex-.12,rex+.22,length(mix(P.xz,q.xz,k)));}
    float nl=max(0.,dot(N,L)*.85+.15);E+=w*vis*nl/(d2+3.)*vec3(1.);vec3 H=normalize(L+V);float r=min(1.,a*a+.9/sqrt(d2+1.)),nh=max(0.,dot(N,H)),r2=r*r,D=r2/(3.14159*pow(nh*nh*(r2-1.)+1.,2.));S+=w*vis*D*max(0.,dot(N,L))/(d2+3.)*.25;}
  float up=.55-.45*N.y;vec3 amb=vec3(up*(.012+.02*smoothstep(3.,-5.,P.y)))*(rp>2.1?.30:.75);                       // walls, floor and smoke, lit by the flame, light the engine back
  return uFC*pw*uFl*95.*(dif*(E*(rp>2.1?.46:.30)+amb)+F0*(S+amb*.9+E*.10));
}
`;
export const METAL_V = `#include <project_vertex>
 vec4 qw=vec4(transformed,1.);vec3 qn=objectNormal;
 #ifdef USE_INSTANCING
 qw=instanceMatrix*qw;qn=mat3(instanceMatrix)*qn;
 #endif
 vW=(modelMatrix*qw).xyz;vWN=mat3(modelMatrix)*qn;`;
export const METAL_P = `
varying vec3 vW;varying vec3 vWN;uniform float kd,tint,frost,skin,uTs,uTm,uCut,uWall,uIn;uniform vec3 off,sect;uniform float uMax;uniform sampler2D HR;
float gAO=1.,gHot=0.,gT=300.,gFr=0.;
vec3 ox(float t){t=clamp(t,0.,1.)*4.;vec3 a=vec3(.80,.76,.70),b=vec3(.80,.58,.30),c=vec3(.52,.28,.20),d=vec3(.30,.22,.36),e=vec3(.24,.32,.42);return t<1.?mix(a,b,t):t<2.?mix(b,c,t-1.):t<3.?mix(c,d,t-2.):mix(d,e,t-3.);}
`;
// Runs after the normal is known: aged surface, braze, oxide colours, frost.
export const METAL_F = `
{ vec3 p=vW-off;float rr=length(p.xz);vec4 a=nz(p*.37),b=nz(p*1.7+a.r*.2),c=nz(p*7.3);float far=length(vViewPosition),fine=1./(1.+far*.12);vec3 w4=wal(p.y).xyz;
  bool tube=kd>.5&&kd<2.5;float bump=.10;
  if(kd<9.5){roughnessFactor=clamp(roughnessFactor+(b.g-.5)*.22+(c.r-.5)*.16,.12,1.);diffuseColor.rgb*=.74+.42*a.r+.12*(c.b-.5);}
  if(tube){ float n=kd<1.5?178.:356.,th=atan(-p.z,p.x)*n/6.2831853,f=abs(fract(th)-.5)*2.,g=kd<1.5?f:1.-f,id=floor(kd<1.5?th+.5:th),h=fract(sin(id*12.9898)*43758.55);
    float px=n*far*.0009/max(rr,.3);g=mix(g,.6,clamp(px*.55-.25,0.,1.));
    vec3 al=mix(diffuseColor.rgb,diffuseColor.rgb*ox(.12+.5*a.b+.25*h),.55)*(.84+.3*h);                                // each tube is tinted a little differently
    float br=smoothstep(.30,.10,g+.12*(c.r-.5));diffuseColor.rgb=mix(al,vec3(.78,.60,.36),br*.75);roughnessFactor=mix(roughnessFactor,.30,br*.6);  // gold-nickel braze in the grooves
    float hot=step(dot(vWN.xz,p.xz),0.);gHot=hot;gAO=mix(.16,1.,smoothstep(0.,.5,g));
    if(hot>.5){diffuseColor.rgb*=mix(vec3(.13,.12,.11),vec3(.5,.46,.42),smoothstep(-.6,-2.2,p.y));roughnessFactor=max(roughnessFactor,.55);}          // the carbon that the wall depends on
    gT=mix(300.,w4.x*1000.,pow(clamp(uPw,0.,1.),.8)); }
  else if(kd<3.5&&kd>2.5){ float n=p.y>-.71?178.:356.,f=abs(fract(atan(-p.z,p.x)*n/6.2831853)-.5)*2.;float k=1.-clamp(n*far*.0009/max(rr,.3)*.8-.3,0.,1.);
    diffuseColor.rgb*=mix(1.,.72+.38*smoothstep(.15,.5,f),k);diffuseColor.rgb*=mix(vec3(1.),ox(.2+.6*a.b),.45);bump=.14; }
  else if(kd<4.5&&kd>3.5){ float s=nz(vec3(p.x*1.1,p.y*.12,p.z*1.1)).r,t=skin>.5&&skin<1.5?.22+.75*smoothstep(-2.3,-4.,p.y)*(.55+.6*s):.15+.75*a.b*(.5+s);
    float weld=skin>.5&&skin<1.5?exp(-pow((fract((p.y+2.34)/.28)-.5)*14.,2.)):0.;diffuseColor.rgb*=mix(vec3(1.),ox(t+.2*weld)*1.15,tint);diffuseColor.rgb*=.72+.5*s;roughnessFactor+=.12*(s-.5)-.1*weld;bump=.12;
    gT=skin>1.5?uTm:skin>.5?uTs:300.;gT=300.+(gT-300.)*(.93+.14*s); if(skin>.5&&skin<1.5&&dot(vWN.xz,p.xz)<0.){gHot=1.;diffuseColor.rgb*=.35;roughnessFactor=.75;} }
  else if(kd<5.5&&kd>4.5){ bump=(.16*fine+.03)*tint;roughnessFactor+=.10*(c.g-.5); }                                               // sand-cast, then machined on the flanges
  else if(kd<6.5&&kd>5.5){ float r=length(p.xz-vec2(1.27,0.));vec4 q=nz(vec3(r*9.,p.y*9.,.37));normal=normalize(normal+(q.xyz-.5)*.16*fine);bump=.02; }
  else if(kd<7.5&&kd>6.5){ diffuseColor.rgb*=mix(vec3(1.),vec3(.55,.42,.40),smoothstep(.45,.75,a.b)*.7);if(p.y<.972&&rr<.5){diffuseColor.rgb*=.55;gHot=1.;} }
  else if(kd<8.5&&kd>7.5){ float ru=smoothstep(.42,.80,a.b*.45+b.r*.35+c.b*.2);diffuseColor.rgb=mix(diffuseColor.rgb,vec3(.13,.075,.045),ru*.5);roughnessFactor=mix(roughnessFactor,.92,ru);metalnessFactor*=1.-ru;bump=.03; }
  else if(kd<9.5&&kd>8.5){ float st=nz(vec3(p.x*.5,p.y*.03,p.z*.5)).r,jl=smoothstep(.06,.0,abs(fract(p.y/1.22)-.5)*1.22);diffuseColor.rgb*=(.45+.9*st)*(1.-.35*jl)*.55;bump=.3; }
  else if(kd>9.5){ float wet=smoothstep(.40,.62,a.r*.55+nz(p*.05).b*.45);roughnessFactor=mix(.78,.10,wet);diffuseColor.rgb*=mix(1.,.45,wet);bump=mix(.4,.03,wet); }
  vec3 nb=(b.rba-.5)*bump+(c.rba-.5)*bump*1.3*fine;
  if(frost>.002){ float up=normalize(vWN).y,m=a.r*.42+b.r*.33+b.g*.15+c.g*.10,k=.98-frost*.90-.05*up;float cv=smoothstep(k-.02,k+.10,m+.12),rim=smoothstep(k-.14,k,m+.12);gFr=cv;                  // rime, growing in patches and lost in patches
    diffuseColor.rgb=mix(mix(diffuseColor.rgb,diffuseColor.rgb*.6+vec3(.20,.24,.28),rim*.55),vec3(.90,.95,1.)*(.80+.26*c.g),cv);metalnessFactor*=1.-max(cv,rim*.45);roughnessFactor=mix(roughnessFactor,.92,max(cv,rim*.6));nb=mix(nb,(b.rba-.5)*.5+(c.rba-.5)*.75*fine,cv);gAO*=mix(1.,.65+.5*b.g,cv); }
  normal=normalize(normal+mat3(viewMatrix)*nb);
}`;
export const METAL_O = `
{ 
#ifdef LITE
 vec3 wN=normal;
#else
 vec3 wN=inverseTransformDirection(normal,viewMatrix);
#endif
 vec3 wV=normalize(cameraPosition-vW);outgoingLight*=gAO;
  float ins=(kd<2.5||gHot>.5)&&gHot>.5?1.:0.;
  outgoingLight+=flameLit(vW,wN,wV,material.diffuseColor,material.specularColor,material.roughness,ins)*gAO*(1.-ins*.6);
  if(ins>.5){float y=vW.y;vec3 g=vec3(1.,.55,.22)*(1.2+16.*smoothstep(-1.6,.6,y));if(uIn>.5){vec3 ax=normalize(vec3(-vW.x,(-.25-y)*.6,-vW.z));float w=max(dot(wN,ax),0.);g*=vec3(1.,.62,.36)*(kd>6.5?.5+w:.05+3.2*w*w*w)*(y<-.3?3.+6.*smoothstep(-4.2,-.6,y):1.)*gAO*(kd>6.5?.10+2.6*nz(vec3(vW.x*5.,y*.9,vW.z*5.)).r*nz(vW*3.1).g:1.);}outgoingLight+=(diffuseColor.rgb*.5+.04)*g*(uPw*uFl+uGr*.1)*gAO*mix(1.,.32,uIn);outgoingLight+=diffuseColor.rgb*vec3(.2,1.,.2)*uGr*4.;}
  if(gT>600.&&(skin>.5||gHot>.5))outgoingLight+=.85*bb(gT)*(1.-gFr)/(1.+400.*uPw);
  if(uIn>.5&&kd<2.5&&gHot>.5){float tn=clamp((gT-300.)/497./pow(max(uPw,.01),.8),0.,1.);vec3 gl=mix(vec3(1.,.11,.015),vec3(1.,.50,.16),smoothstep(.93,1.,tn))*exp((tn-1.)*24.)*42.*uPw;outgoingLight+=gl*(.5+.5*gAO);}
  if(uWall>.5&&kd<2.5&&kd>.5){vec3 q=gHot>.5?texture2D(HR,vec2((gT-300.)/550.,.5)).rgb:vec3(.02,.04,.10);outgoingLight=outgoingLight*.05+q*(.55+.45*gAO);}
  if(!gl_FrontFacing&&uCut>.5)outgoingLight=sect*(.10*uLamp+.30*uPw)+outgoingLight*.12;
  if(kd<4.5&&kd>3.5&&gHot<.5){float rm=1.-abs(dot(wN,wV));rm=smoothstep(.55,1.,rm)*smoothstep(.55,.85,abs(dot(wN.xz,normalize(vW.xz))));outgoingLight+=uLamp*rm*rm*(vec3(1.,.42,.12)*.55*smoothstep(-.1,.6,wN.x)+vec3(.55,.75,1.)*.30*smoothstep(-.1,.6,-wN.x))*(1.-gFr);}
  float mx=max(outgoingLight.r,max(outgoingLight.g,outgoingLight.b));{float ed=dot(normalize(vWN),wV),ef=smoothstep(.1,.9,abs(ed)/(fwidth(ed)+1e-3))*smoothstep(.04,.24,abs(dot(normalize(cross(dFdx(vW),dFdy(vW))),wV)));outgoingLight*=min(1.,uMax*mix(.10,1.,ef)/max(mx,1e-4));}      // a facet seen edge-on is thinner than a pixel: no spark may start there
}`;

// ---------- everything in the air, in one low-resolution pass ----------
export const VOL = `
#include <packing>
varying vec2 uv_;uniform sampler2D tD,F0,F1,SM;uniform mat4 iPV,SMm;uniform vec3 cam,Lp[6],Lc[6];uniform float Li[6];uniform int nF,nV,nS,nT;uniform float uFm,uRj,jit,ph,uFall,uCold,uTear,uLox,uFilm,uSoot,uSmk,uIn,uLq,uCut,VT,VB,VR;uniform vec4 uCP;uniform vec2 rs;
const float PI=3.14159;
vec4 fld(float r,float y){vec2 u=vec2(r/VR,(y-VT)/(VB-VT));return mix(texture2D(F0,u),texture2D(F1,u),uFm);}
float air(vec3 L,vec3 d,float t,float h0){float b=dot(cam-L,d),h=sqrt(max(dot(cam-L,cam-L)-b*b,0.)+h0*h0);return(atan((t+b)/h)-atan(b/h))/h;}   // light scattered along the ray by a point lamp in even haze
vec2 cyl(vec2 o,vec2 d,float R){float a=max(dot(d,d),1e-6),b=dot(o,d),c=dot(o,o)-R*R,q=b*b-a*c;if(q<0.)return vec2(1.,-1.);q=sqrt(q);return vec2(-b-q,-b+q)/a;}
vec2 slab(float o,float d,float a,float b){d=abs(d)<1e-5?1e-5:d;float t0=(a-o)/d,t1=(b-o)/d;return vec2(min(t0,t1),max(t0,t1));}
vec2 isect(vec2 a,vec2 b){return vec2(max(a.x,b.x),min(a.y,b.y));}
void main(){
  float zd=texture2D(tD,uv_).r;vec4 q=iPV*vec4(uv_*2.-1.,zd*2.-1.,1.);vec3 e=q.xyz/q.w-cam;float tm=length(e);vec3 d=e/tm;if(zd>.99999)tm=90.;vec2 jc=mod(floor(gl_FragCoord.xy),3.);float j=fract((3.*mod(jc.x+jc.y,3.)+mod(jc.x+2.*jc.y,3.)+.5)/9.+jit);
  vec3 col=vec3(0.);float tr=1.;if(uLq>.5){gl_FragColor=vec4(0.,0.,0.,1.);return;}
  vec2 cutR=vec2(0.,tm);if(uCut>.5){float dn=dot(uCP.xyz,d),dd=-(dot(uCP.xyz,cam)+uCP.w)/(abs(dn)<1e-5?1e-5:dn);if(dn>0.)cutR.x=max(0.,dd);else cutR.y=min(tm,dd);}
  vec3 fl=uFC*uPw*uFl+vec3(.25,1.,.25)*uGr*.12;
#ifndef FIRE

  // cold vapour rolling off the oxygen side and down the engine
  if(uCold>.01&&uIn<.5){ vec2 s=isect(isect(cyl(cam.xz-vec2(.45,0.),d.xz,2.5),slab(cam.y,d.y,-4.6,2.0)),vec2(0.,tm));
    if(s.y>s.x){float h=(s.y-s.x)/float(nV);vec3 sun=normalize(Lp[0]-vec3(0.));float fw=max(0.,dot(d,normalize(Lp[0]-cam)));
      for(int i=0;i<nV;i++){vec3 p=cam+d*(s.x+h*(float(i)+j));float y=p.y,r=length(p.xz),fall=max(0.,1.38-y),rb=(y<.9?wal(max(y,zex)).y+.10:.62);
        vec3 w=vec3(p.x,p.y+uFall,p.z);vec4 a=nz(w*vec3(.33,.20,.33));vec4 b=nz(vec3(p.x,p.y+uFall*1.35,p.z)*vec3(.95,.55,.95)+(a.rba-.5)*.35);
        float o=(a.b-.5)*.55*min(1.,fall),sh=exp(-pow((r-rb-.05-.07*fall+o)/(.07+.10*fall),2.))*smoothstep(1.56,1.2,y)*exp(-fall*.50);
        float rq=length(p.xz-vec2(1.27,0.)),f2=max(0.,1.55-y),pu=exp(-pow(max(0.,rq-.40-.05*f2+o)/(.09+.12*f2),2.))*smoothstep(1.9,1.5,y)*exp(-f2*.62);
        float n=smoothstep(.40+.16*uTear,.80,a.r*.5+b.r*.5)*(.35+.95*b.g),dn=(sh*1.1+pu*1.5)*n*uCold*3.4;if(dn<.004)continue;
        vec3 L0=Lp[0]-p,L1=Lp[1]-p,L2=Lp[2]-p;float fd=length(p.xz)+.5,ly=max(1.,p.y+6.);
        vec3 li=uLamp*(Lc[0]*(2.0+16.*pow(fw,6.))*18./dot(L0,L0)*.16+Lc[1]*16./dot(L1,L1)*.42+Lc[2]*.40/(dot(L2,L2)+.2)+vec3(.018,.024,.032))+fl*26./(ly*ly+9.);
        float k=1.-exp(-dn*h);col+=tr*li*k;tr*=1.-k;if(tr<.03)break;}}}

#else
  // the jet: our computed temperature and pressure decide the glow; the sheath and the eddies are drawn
  if(uPw>.003||uGr>.01||uLox>.01){ vec2 s=isect(isect(cyl(cam.xz,d.xz,2.75),slab(cam.y,d.y,-18.8,VT)),cutR);
    if(s.y>s.x){float h=(s.y-s.x)/float(nF);h=max(h,.02);
      for(int i=0;i<nF;i++){float t=s.x+h*(float(i)+j);if(uIn>.5){float v=(float(i)+j)/float(nF),ln=s.y-s.x;t=s.x+ln*pow(v,2.4);h=ln*2.4*pow(v,1.4)/float(nF);}if(t>s.y)break;vec3 p=cam+d*t;float r=length(p.xz),y=p.y,dn=zex-y;if(dn<0.&&r>wal(y).y+.02)continue;
        vec4 f=fld(r,y);float T=f.r*4000.,pb=pow(10.,f.g-5.),x=r/(rex*mix(uRj,1.,smoothstep(1.,12.,dn)*.4)),cr=smoothstep(.8,9.,dn);
        vec3 w=vec3(p.x,y+ph,p.z);vec4 a=nz(w*vec3(.21,.085,.21)),b=nz(vec3(p.x,y+ph*1.25,p.z)*vec3(.62,.27,.62)+(a.rba-.5)*.5);float tb=a.r*.55+b.r*.45,fi=dn<0.?0.:min(1.,dn*.35);
        float em=f.b*pow(max(pb,.01),dn<0.?.30:.75)*exp(clamp(-8200.*(1./max(T,500.)-1./2000.),-9.,3.))*mix(1.,.45+1.15*tb,.35+.65*fi)*.95;em=em*1.5/(1.+em*.02);
        float ab=f.b*(.05+.03*min(pb,6.));vec3 c=mix(vec3(1.,.25,.035),vec3(1.,.62,.26),clamp((T-1700.)/1400.,0.,1.));
        if(dn<0.){c*=mix(vec3(1.,.70,.42),vec3(1.),smoothstep(-.4,.6,y));em*=mix(.35,.05,smoothstep(0.,.8,y));ab*=.6;if(y>-1.2){float q0=smoothstep(.30,.92,y);vec3 sp=vec3(p.x,(y+ph)*.11,p.z)*7.;vec4 m=nz(sp),m2=nz(sp*2.7+m.rba*.2);float rk=smoothstep(.42,.70,m.r*.55+m2.r*.45);em*=mix(1.,.10+4.5*rk*rk*rk,q0);ab+=q0*(1.-rk)*.9;}else {float q1=nz(vec3(p.x*2.2,(y+ph)*.22,p.z*2.2)).r;em*=(.10+4.8*q1*q1*q1)*mix(1.,.38,uIn);}}
        if(uIn>.5){float nr=smoothstep(.15,3.2,t),rw=dn<0.?wal(y).y:rex,co=exp(-r*r/(rw*rw*.13));em*=nr*mix(.05,1.7,co)*pow(clamp(T/3300.,.3,1.1),dn<0.?5.:1.)*(dn<0.?1.:2.2);ab*=.15+.35*nr;}
        vec3 j3=c*em*1.35*uSoot+vec3(1.,.36,.10)*em*(1.-uSoot)*.6;
        if(dn>-.02){ // turbine exhaust: a dark, fuel-rich sleeve that lights where air reaches it
          x+=(a.r-.5)*.9*cr+(b.b-.5)*.45*cr;float str=nz(vec3(p.x*.9,(y+ph)*.10,p.z*.9)).r,g=.075*dn,xo=1.0+.006*dn,front=dn+(a.b-.5)*3.2+(str-.5)*2.4,lit=smoothstep(.4,3.0,front);
          float slv=smoothstep(xo-.20-g*.6,xo-.06,x+(b.r-.5)*.16*fi)*smoothstep(xo+.10+g,xo+.0,x+(b.b-.5)*.22*fi);
          float dark=slv*(1.-lit)*uFilm;j3*=1.-.55*dark;j3+=vec3(1.,.24,.05)*dark*.16*(.4+1.2*str);ab+=dark*4.6*(.55+.8*str);
          float body=smoothstep(.30,.62,tb+.10)*(.25+1.6*b.g*b.g);j3+=mix(vec3(1.,.20,.025),vec3(1.,.44,.095),clamp(body*1.1-.2,0.,1.))*slv*lit*body*8.*exp(-dn*.04);ab+=slv*lit*(.18+.75*body);}
        j3*=min(1.,uPw*1.6)*uFl;ab*=min(1.,uPw*3.);
        if(uGr>.01){float gl=dn<0.?exp(-r*r*2.)*.9:exp(-dn*.55)*smoothstep(1.05,.25,x+(tb-.5)*.9);j3+=vec3(.22,1.,.20)*uGr*gl*(6.+10.*tb);}
        if(uLox>.01&&dn>-1.5){float yy=y+uFall*3.;vec4 k=nz(vec3(p.x*.42,yy*.22,p.z*.42));float ed=smoothstep(1.02+.05*dn,.70,x+(k.r-.5)*.8)*smoothstep(.34,.66,k.r+.12)*exp(-max(dn,0.)*.13);vec3 L0=Lp[0]-p,L1=Lp[1]-p;
          vec3 li=uLamp*(Lc[0]*42./dot(L0,L0)+Lc[1]*22./dot(L1,L1)+vec3(.02,.028,.04))+vec3(.2,1.,.2)*uGr*2.5+fl*2.;float s1=ed*uLox*1.9*(.5+k.g);j3+=li*s1*.55;ab+=s1;}
        float k=exp(-ab*h);col+=tr*j3*(ab*h>1e-3?(1.-k)/ab:h);tr*=k;if(tr<.015)break;}}}

  // the bucket turns the flame; smoke and steam roll away with it
  if(uSmk>.1&&uIn<.5){ vec3 J=vec3(-.949,0.,-.316),K=vec3(.316,0.,-.949),I=vec3(0.,-18.6,0.);vec3 o=cam-I;vec3 lo=vec3(dot(o,J),o.y,dot(o,K)),ld=vec3(dot(d,J),d.y,dot(d,K));
    vec2 s=isect(isect(isect(slab(lo.x,ld.x,-7.,uSmk),slab(lo.y,ld.y,-1.4,12.)),slab(lo.z,ld.z,-12.,12.)),vec2(0.,tm));
    if(s.y>s.x){float h=(s.y-s.x)/float(nT);for(int i=0;i<nT;i++){vec3 p=lo+ld*(s.x+h*(float(i)+j));float l=max(p.x,0.),W=2.6+.34*l,H=1.6+.42*l;
      vec4 a=nz(vec3(p.x-ph*.55,p.y-ph*.05,p.z)*.055),b=nz(vec3(p.x-ph*.8,p.y-ph*.12,p.z)*.16+(a.rba-.5)*.3);float n=a.r*.6+b.r*.4;
      float bo=exp(-pow(p.z/W,2.))*smoothstep(H,H*.25,p.y+(a.b-.5)*H)*smoothstep(-6.,-1.,p.x)*smoothstep(uSmk,uSmk-6.,p.x),dn=bo*smoothstep(.40,.66,n+.12*bo);if(dn<.004)continue;
      float hot=exp(-l*.11)*smoothstep(H*.75,0.,p.y)*uPw;vec3 fc=mix(vec3(1.,.22,.04),vec3(1.,.55,.20),clamp(b.g*1.5-.3,0.,1.));
      float ld2=dot(p-vec3(0.,5.,0.),p-vec3(0.,5.,0.));vec3 li=fl*(130./(ld2+16.)+18./(l*l+20.))*.42+uLamp*vec3(.010,.013,.018);float sg=dn*.85;
      vec3 jj=li*sg*mix(.55,.95,smoothstep(8.,22.,l))+fc*hot*dn*(.3+dn)*16.*uFl;float k=exp(-sg*h);col+=tr*jj*(1.-k)/sg;tr*=k;if(tr<.02)break;}}}

#endif
  // haze: lamps bloom in it, and the shadowed lamp cuts shafts through it
  vec3 hz=vec3(0.);if(uIn<.5){
#ifndef FIRE
    for(int i=1;i<6;i++)hz+=Lc[i]*Li[i]*air(Lp[i],d,tm,.07);hz+=Lc[0]*.55*air(Lp[0],d,tm,.10);hz*=uLamp*.017;
    if(nS>0){vec4 o4=SMm*vec4(cam,1.),d4=SMm*vec4(d,0.);float te=min(tm,24.),h=te/float(nS),ac=0.;for(int i=0;i<nS;i++){float t=h*(float(i)+j);vec3 p=cam+d*t;vec4 c=o4+d4*t;if(c.w<=0.)continue;vec3 m=c.xyz/c.w;float rr=length(m.xy-.5)*2.;if(rr>1.)continue;float lit=step(m.z-.0008,unpackRGBAToDepth(texture2D(SM,m.xy)));vec3 L=p-Lp[0];ac+=lit*smoothstep(1.,.35,rr)/(dot(L,L)+1.)*(.45+1.1*nz(p*.06+vec3(0.,ph*.002+uFall*.02,0.)).r)*h;}
      hz+=Lc[0]*ac*uLamp*.30*(.5+1.7*pow(max(0.,dot(d,normalize(Lp[0]-cam))),4.));}
#else
    if(uPw+uGr>.003){float g=air(vec3(0.,-6.5,0.),d,tm,1.6)*.5+air(vec3(0.,-10.5,0.),d,tm,1.8)+air(vec3(-2.,-16.5,-.7),d,tm,2.4)*1.3;hz+=fl*g*.085;}
#endif
  }
  col+=hz*mix(.45,1.,tr);
  gl_FragColor=vec4(min(col,vec3(3e3)),tr);
}`;

// ---------- the camera and the eye ----------
export const POST = {
  down: `varying vec2 uv_;uniform sampler2D t,tV;uniform vec2 px;uniform float first;vec3 g(vec2 o){vec3 c=texture2D(t,uv_+o*px).rgb;if(first>.5){vec4 v=texture2D(tV,uv_+o*px);c=min(max(c*v.a+v.rgb,vec3(0.)),vec3(4e3));c/=1.+max(c.r,max(c.g,c.b))*.012;}return c;}
   void main(){gl_FragColor=vec4((g(vec2(-1.,-1.))+g(vec2(1.,-1.))+g(vec2(-1.,1.))+g(vec2(1.,1.)))*.15+g(vec2(0.))*.2+(g(vec2(-2.,0.))+g(vec2(2.,0.))+g(vec2(0.,-2.))+g(vec2(0.,2.)))*.05,1.);}`,
  up: `varying vec2 uv_;uniform sampler2D t;uniform vec2 px;uniform float k;void main(){vec3 c=texture2D(t,uv_).rgb*4.;c+=(texture2D(t,uv_+px*vec2(-1.,0.)).rgb+texture2D(t,uv_+px*vec2(1.,0.)).rgb+texture2D(t,uv_+px*vec2(0.,-1.)).rgb+texture2D(t,uv_+px*vec2(0.,1.)).rgb)*2.;c+=texture2D(t,uv_-px).rgb+texture2D(t,uv_+px).rgb+texture2D(t,uv_+px*vec2(1.,-1.)).rgb+texture2D(t,uv_+px*vec2(-1.,1.)).rgb;gl_FragColor=vec4(c/16.*k,1.);}`,
  // an eye: quick to stop down, slow to open, never fully open; a dark place stays dark
  expo: `varying vec2 uv_;uniform sampler2D t,prev;uniform float dt,k0,fx;void main(){float a=0.,W=0.;for(int y=0;y<6;y++)for(int x=0;x<6;x++){vec2 u=(vec2(float(x),float(y))+.5)/6.;vec3 c=texture2D(t,u).rgb;float l=dot(c,vec3(.2126,.7152,.0722)),w=1.2-length(u-.5);a+=w*log2(l+.004);W+=w;}
   float L=exp2(a/W),g=clamp(.95*pow(L/.12,-.74)*k0,.012,1.9),p=texture2D(prev,vec2(.5)).r;if(fx>0.)g=fx;float k=dt>50.?1.:1.-exp(-dt*(g<p?4.5:.7));gl_FragColor=vec4(dt>50.?g:mix(p,g,k));}`,
  air: `varying vec2 uv_;uniform sampler2D tV,tD;uniform vec2 px,nf;float lz(float z){return nf.x*nf.y/(nf.y-z*(nf.y-nf.x));}
   void main(){float z=lz(texture2D(tD,uv_).r),W=0.;vec4 s=vec4(0.);for(int y=-1;y<2;y++)for(int x=-1;x<2;x++){vec2 u=uv_+vec2(float(x),float(y))*px;float d=(lz(texture2D(tD,u).r)-z)/(z*.12+.05),w=1./(1.+d*d*d*d)+1e-3;s+=texture2D(tV,u)*w;W+=w;}gl_FragColor=s/W;}`,
  // joint-bilateral upsample of the air over the metal, heat shimmer, bloom, exposure, film curve, grain
  out: `varying vec2 uv_;uniform sampler2D tC,tD,tV,tB,tE;uniform highp sampler3D N3;uniform vec2 px,vs,nf;uniform vec4 ax;uniform float gr,bl,sh,ph,asp,ex;
   float lz(float z){return nf.x*nf.y/(nf.y-z*(nf.y-nf.x));}
   float h(vec2 p){vec3 q=fract(p.xyx*.1031);q+=dot(q,q.yzx+33.33);return fract((q.x+q.y)*q.z);}
   vec3 film(vec3 x){x=mat3(.59719,.076,.0284,.35458,.90834,.13383,.04823,.01566,.83777)*x;x=(x*(x+.0245786)-.000090537)/(x*(.983729*x+.4329510)+.238081);return clamp(mat3(1.60475,-.10208,-.00327,-.53108,1.10813,-.07276,-.07367,-.00605,1.07602)*x,0.,1.);}
   vec4 airAt(vec2 u,float z){vec2 f=u*vs,i=floor(f);f-=i+.5;vec4 s=vec4(0.);float W=0.;
    #if TAPS==9
    for(int y=-1;y<2;y++)for(int x=-1;x<2;x++){vec2 o=vec2(float(x),float(y)),c=(i+o+.5)/vs,g=exp(-.6*(o-f)*(o-f));float d=abs(lz(texture2D(tD,c).r)-z)/(z*.06+.02),w=g.x*g.y*(1./(1.+d*d*d)+1e-4);s+=texture2D(tV,c)*w;W+=w;}
    #else
    for(int k=0;k<5;k++){vec2 o=k==0?vec2(0.):k==1?vec2(-.75,-.4):k==2?vec2(.4,-.75):k==3?vec2(.75,.4):vec2(-.4,.75),c=u+o/vs;float d=abs(lz(texture2D(tD,c).r)-z)/(z*.06+.02),w=1./(1.+d*d*d)+1e-4;s+=texture2D(tV,c)*w;W+=w;}
    #endif
    return s/W;}
   void main(){vec2 u=uv_;if(sh>.001){vec2 a=(u-ax.xy)*vec2(asp,1.),b=(ax.zw-ax.xy)*vec2(asp,1.);float L2=max(dot(b,b),1e-5),k=clamp(dot(a,b)/L2,-.25,1.),w=length(a-b*k)/sqrt(L2);vec4 n=texture(N3,vec3(u*vec2(asp,.8)*4.+vec2(0.,ph*.11),ph*.01));u+=(n.rb-.5)*sh*.085*exp(-w*w*14.)*smoothstep(-.25,.05,k);}
    float z=lz(texture2D(tD,u).r);vec4 s=airAt(u,z);vec2 e1=.5/px;float za=lz(texture2D(tD,u+e1*2.*vec2(1.,0.)).r),zb=lz(texture2D(tD,u-e1*2.*vec2(1.,0.)).r),zc=lz(texture2D(tD,u+e1*2.*vec2(0.,1.)).r),zd=lz(texture2D(tD,u-e1*2.*vec2(0.,1.)).r);
    if(max(max(za,zb),max(zc,zd))-min(min(za,zb),min(zc,zd))>.05*z)s=s*.5+(airAt(u,za)+airAt(u,zb)+airAt(u,zc)+airAt(u,zd))*.125;       // on an outline, take the air in front of both sides
    vec3 c=texture2D(tC,u).rgb*s.a+s.rgb;c=min(max(c,vec3(0.)),vec3(4e3));if(!(c.r+c.g+c.b>=0.))c=vec3(0.);
    #ifdef BLOOM
    float e=texture2D(tE,vec2(.5)).r;c=mix(c,texture2D(tB,uv_).rgb*bl*1.6,.11);
    #else
    float e=ex;
    #endif
    c*=e;vec2 q=(uv_-.5)*vec2(min(1.35,px.x/px.y),1.);c*=mix(1.,.42,smoothstep(.12,.95,dot(q,q)*1.7));
    c=film(c*1.55);c=mix(c*12.92,1.055*pow(max(c,vec3(1e-5)),vec3(1./2.4))-.055,step(.0031308,c));float l=dot(c,vec3(.3,.6,.1)),n=h(gl_FragCoord.xy+fract(gr*7.31)*517.)+h(gl_FragCoord.yx+fract(gr*3.77)*311.)-1.;c+=n*.030*(1.-l*.75);gl_FragColor=vec4(c,1.);}`
};

// ---------- the same metal for weak machines: one program, two noise reads, the lamps and their openings written out ----------
export const LITE_V = `varying vec3 vW;varying vec3 vWN;uniform vec2 uSink;
#include <common>
#include <clipping_planes_pars_vertex>
void main(){vec3 transformed=position,objectNormal=normal;vec4 mvPosition=vec4(transformed,1.);
 #ifdef USE_INSTANCING
 mvPosition=instanceMatrix*mvPosition;objectNormal=mat3(instanceMatrix)*objectNormal;
 #endif
 if(uSink.y>.5)mvPosition.xy*=1.-uSink.x*sign(dot(objectNormal.xy,mvPosition.xy))/length(mvPosition.xy);   // the smooth tube wall sinks out of sight as the real tubes take over
 vec4 w=modelMatrix*mvPosition;vW=w.xyz;vWN=mat3(modelMatrix)*objectNormal;mvPosition=viewMatrix*w;gl_Position=projectionMatrix*mvPosition;
 #include <clipping_planes_vertex>
}`;
export const LITE_F = `
#include <common>
#include <packing>
#include <clipping_planes_pars_fragment>
struct Met{vec3 diffuseColor,specularColor;float roughness;};
uniform vec3 color,emissive;uniform float metal,rough,shOn;uniform vec3 Lp[3],Ld[2],Lk[3];uniform vec2 Lcs;uniform sampler2D SA,SB;uniform mat4 SMa,SMb;
float shd(sampler2D m,mat4 M,vec3 p){vec4 q=M*vec4(p,1.);vec3 c=q.xyz/q.w;vec2 s=vec2(textureSize(m,0)),f=c.xy*s-.5,i=floor(f);f-=i;vec4 r;for(int k=0;k<4;k++)r[k]=step(c.z-.0014,unpackRGBAToDepth(texture2D(m,(i+vec2(k&1,k>>1)+.5)/s)));return mix(mix(r.x,r.y,f.x),mix(r.z,r.w,f.x),f.y);}
vec3 mirror(vec3 R,float ro){float k=mix(60.,3.,sqrt(ro));vec3 e=vec3(.012,.016,.022);e+=(k+1.)*(vec3(.81,.9,1.)*.077*pow(max(dot(R,vec3(-.70,.155,-.70)),0.),k)+vec3(.75,.84,.95)*.030*pow(max(dot(R,vec3(-.79,.47,.39)),0.),k)+vec3(1.,.6,.28)*.019*pow(max(dot(R,vec3(.755,.11,-.65)),0.),k)+vec3(.35,.5,.65)*.006*pow(max(dot(R,vec3(.8,.24,.56)),0.),k));e+=vec3(.43,.56,.69)*.11*smoothstep(.5,1.,R.y)+vec3(.13,.19,.25)*.12*smoothstep(0.,-.8,R.y);return e;}
void main(){
 #include <clipping_planes_fragment>
 vec3 p=vW-off,G=normalize(vWN),normal=gl_FrontFacing?G:-G,V=normalize(cameraPosition-vW);float rr=length(p.xz),far=length(cameraPosition-vW);vec4 a=nz(p*.37),c=nz(p*2.9);Met material;vec4 diffuseColor=vec4(color*(.72+.44*a.r+.14*(c.b-.5)),1.);float ro=clamp(rough+(c.g-.5)*.3+far*.006,.12,1.),me=metal,bump=.10;
 bool tub=kd<2.5&&kd>.5;vec3 tn=normal,tt=vec3(1.,0.,0.),tb=vec3(0.,1.,0.);float tf=1.,ts=0.;
 { vec3 dx=dFdx(normal),dy=dFdy(normal);float v=min(.35*(dot(dx,dx)+dot(dy,dy)),.22);if(!tub)ro=clamp(sqrt(sqrt(ro*ro*ro*ro+v*v*4.)),ro,1.); }      // an edge smaller than a pixel becomes a duller one, not a spark
 if(tub){float n=kd<1.5?178.:356.,u=atan(-p.z,p.x)*n/6.2831853+(kd<1.5?.5:0.),k=floor(u),h=fract(sin(k*12.9898)*43758.55),in_=uIn>.5||dot(G.xz,p.xz)<0.?1.:0.,sg=1.-2.*in_,sl=wal(p.y).z;ts=(fract(u)-.5)*2.;
  vec2 ur=p.xz/rr;tt=vec3(-ur.y,0.,ur.x)*-1.;tn=normalize(vec3(ur.x,-sl,ur.y))*sg;tb=normalize(vec3(ur.x*sl,1.,ur.y*sl));
  float w=length(vec2(dot(dFdx(vW),tt),dot(dFdy(vW),tt)))*n/(6.2831853*rr);tf=smoothstep(.46,.17,w);float gn=0.,fq=1.;for(int o=0;o<5;o++){float x=u*fq,i0=floor(x),q=fract(x);q=q*q*(3.-2.*q);gn+=(mix(fract(sin((i0+float(o)*31.)*12.9898)*43758.55),fract(sin((i0+1.+float(o)*31.)*12.9898)*43758.55),q)-.5)*smoothstep(.42,.2,w*fq)*(o==0?.5:1.);fq*=.5;}gn*=1.-.6*tf;                                                // w: tubes per pixel. Three pixels a tube and they start to show, six and they are whole
  float g=1.-abs(ts),br=mix(.17,smoothstep(.30,.10,g),tf);diffuseColor.rgb=mix(diffuseColor.rgb*(.90+.55*gn+.20*(h-.5)*tf+.30*(nz(vec3(ur*5.3,p.y*.05)).a-.5)),vec3(.78,.60,.36),br*.75);gAO=mix(.76,mix(.16,1.,smoothstep(0.,.5,g)),tf);
  normal=normalize(tn*sqrt(max(1.-ts*ts*tf*tf,.02))+tt*ts*tf);ro=sqrt(sqrt(ro*ro*ro*ro+min(w*w,.09)*tf));
  if(in_>.5){gHot=1.;diffuseColor.rgb*=mix(vec3(.13,.12,.11),vec3(.5,.46,.42),smoothstep(-.6,-2.2,p.y));ro=max(ro,.55);}gT=mix(300.,wal(p.y).x*1000.,pow(clamp(uPw,0.,1.),.8));}
 else if(kd<3.5&&kd>2.5)diffuseColor.rgb*=mix(vec3(1.),ox(.2+.6*a.b),.45);
 else if(kd<4.5&&kd>3.5){bool nx=skin>.5&&skin<1.5;diffuseColor.rgb*=mix(vec3(1.),ox(nx?.22+.75*smoothstep(-2.3,-4.,p.y)*(.55+.6*a.g):.15+.9*a.b*a.r*1.4)*1.15,tint)*(.72+.5*a.g);gT=skin>1.5?uTm:skin>.5?uTs:300.;gT=300.+(gT-300.)*(.93+.14*a.r);if(nx&&dot(G.xz,p.xz)<0.){gHot=1.;diffuseColor.rgb*=.35;ro=.75;}}
 else if(kd<7.5&&kd>6.5){if(p.y<.972&&rr<.5){diffuseColor.rgb*=.55;gHot=1.;}}
 else if(kd<8.5&&kd>7.5){float ru=smoothstep(.42,.80,a.b*.55+c.r*.45);diffuseColor.rgb=mix(diffuseColor.rgb,vec3(.13,.075,.045),ru*.5);ro=mix(ro,.92,ru);me*=1.-ru;bump=.04;}
 else if(kd<9.5&&kd>8.5){diffuseColor.rgb*=(.45+.9*nz(vec3(p.x*.5,p.y*.03,p.z*.5)).r)*.55;bump=.3;}
 else if(kd>9.5){float w=smoothstep(.40,.62,a.r*.55+nz(p*.05).b*.45);ro=mix(.78,.10,w);diffuseColor.rgb*=mix(1.,.45,w);bump=mix(.4,.03,w);}
 if(frost>.002){float m=a.r*.45+c.r*.37+c.g*.18,k=.98-frost*.90-.05*G.y;gFr=smoothstep(k-.02,k+.10,m+.12);diffuseColor.rgb=mix(diffuseColor.rgb,vec3(.90,.95,1.)*(.80+.26*c.g),gFr);me*=1.-gFr;ro=mix(ro,.92,gFr);bump=mix(bump,.6,gFr);}
 normal=normalize(normal+(c.rba-.5)*bump*(tub?.35:1.));
 material.diffuseColor=diffuseColor.rgb*(1.-me);material.specularColor=mix(vec3(.04),diffuseColor.rgb,me);material.roughness=tub?mix(max(ro,.7),ro,tf):ro;
 vec3 R=reflect(-V,normal),outgoingLight=vec3(0.);float nv=max(dot(normal,V),0.);
 for(int i=0;i<3;i++){vec3 L=Lp[i]-vW;float d2=dot(L,L);L/=sqrt(d2);float nl=max(dot(normal,L),0.);if(nl<=0.&&!tub)continue;float at=1./(d2+.05);if(i<2)at*=smoothstep(i==0?Lcs.x:Lcs.y,(i==0?Lcs.x:Lcs.y)*.35+.65,dot(-L,Ld[i]));
  if(shOn>.5){if(i==0&&at>1e-5)at*=shd(SA,SMa,vW+G*.012);if(i==1&&at>1e-5)at*=shd(SB,SMb,vW+G*.012);}
  vec3 H=normalize(L+V);float nh=max(dot(normal,H),0.),a2=ro*ro*ro*ro,q=nh*nh*(a2-1.)+1.;float sp=nl*a2/(3.1416*q*q);
  if(tub&&tf<.999){float ht=dot(H,tt),hn=dot(H,tn),hb=dot(H,tb),hr2=max(ht*ht+hn*hn,1e-4),vt=dot(V,tt),vn=dot(V,tn),lt=dot(L,tt),ln=dot(L,tn),d2=hb*hb/hr2+.0006;              // closed form of the highlight averaged over a round tube, checked against a numerical sum
   float av=a2/(2.*pow(a2+d2,1.5))*max(0.,ht*vt+hn*vn)*max(0.,ht*lt+hn*ln)/(hr2*2.*max(.05,sqrt(vt*vt+vn*vn)))*smoothstep(-.05,.25,hn)*smoothstep(-.1,.3,ln);sp=mix(av,sp,tf);}
  if(tub&&i==1)at*=.35;                                                                                                                      // its shadow edges cut the bundle into shards
  outgoingLight+=Lk[i]*at*(nl*material.diffuseColor*.3183+material.specularColor*sp*(ro*.25+.25));}
 if(tub&&gHot<.5){float az=atan(p.z,p.x),n2=sqrt(1.+wal(p.y).z*wal(p.y).z);                                                     // two tall flagged strip lights that only the tubes see: one cold, one warm, each a streak down the bundle
  for(int j=0;j<2;j++){vec3 K=j==0?vec3(-4.33,1.8,2.5):vec3(4.10,.61,2.87);vec2 lh=K.xz-p.xz;float ht=-dot(V,tb)*n2,sl=wal(p.y).z,h=0.,fa=(az-K.y)/(j==0?.15:.13),l2=dot(lh,lh);for(int k=0;k<3;k++)h=clamp(ht*sqrt(l2+h*h)-sl*dot(p.xz/rr,lh),-3.-p.y,3.-p.y);  // the point of the strip that this bit of wall mirrors
   vec3 L=normalize(vec3(lh.x,h,lh.y)),H=normalize(L+V);float r2=max(ro*.72,.2),a2=r2*r2*r2*r2,q=pow(max(dot(normal,H),0.),2.)*(a2-1.)+1.,hx=dot(H,tt),hn=dot(H,tn),hb=dot(H,tb),hr=max(hx*hx+hn*hn,1e-4),vt=dot(V,tt),vn=dot(V,tn),lt=dot(L,tt),ln=dot(L,tn);
   float av=a2/(2.*pow(a2+hb*hb/hr+.0006,1.5))*max(0.,hx*vt+hn*vn)*max(0.,hx*lt+hn*ln)/(hr*2.*max(.05,sqrt(vt*vt+vn*vn)))*smoothstep(-.05,.25,hn)*smoothstep(-.05,.35,ln);
   outgoingLight+=(j==0?Lk[1]*.72:Lk[2]*4.2)/(l2+h*h)*(.03+.97*exp(-fa*fa))*mix(av,min(max(dot(normal,L),0.)*a2/(3.1416*q*q),3.)*.6,tf)*(r2*.25+.25)*mix(material.specularColor,vec3(dot(material.specularColor,vec3(.33))),.65)*mix(1.,gAO,.5);}}
 vec3 e=tub&&tf<.999?mix((mirror(reflect(-V,normalize(tn*.55+tt*.83)),ro)+mirror(reflect(-V,tn),ro)+mirror(reflect(-V,normalize(tn*.55-tt*.83)),ro))/3.,mirror(R,ro),tf):mirror(R,ro);
 outgoingLight+=uLamp*(e*.6*(material.specularColor+(1.-ro)*.5*pow(1.-nv,5.))+material.diffuseColor*(.05+.03*normal.y));
 vec3 vViewPosition=vec3(0.);
`;

// ---------- a work lamp: hot bulb, ribbed reflector, wire guard; every edge is worked out per pixel, so it is round at any size ----------
export const LAMP = {
  v: 'varying vec2 q;void main(){q=position.xy;gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.);}',
  f: `varying vec2 q;uniform vec3 c;uniform float k;float wire(float d,float w,float f){return clamp((w-d)/f+.5,0.,1.)*min(1.,2.*w/f);}
   void main(){float r=length(q),f=max(fwidth(q.x),fwidth(q.y))*1.2+1e-5,a=clamp((1.-r)/f+.5,0.,1.);if(a<=0.)discard;float an=atan(q.y,q.x),rib=.75+.25*cos(an*26.)*smoothstep(.12,.02,f/max(r,.05));
    float hot=exp(-r*r*60.)*46.+exp(-r*r*9.)*1.5,ref=(.13+.45*pow(1.-r,1.5))*rib;float sp=abs(fract(an/6.2831853*8.)-.5)*.785*r,g=max(wire(abs(.785*r*.5-sp),.017,f),max(wire(abs(r-.46),.017,f),wire(abs(r-.78),.017,f)));g=max(g,smoothstep(.93,.95,r));
    gl_FragColor=vec4(c*k*(hot+ref)*(1.-.88*g*(1.-.7*exp(-r*r*20.))),a);}`,
  hv: 'attribute vec4 a;attribute vec3 c;varying vec3 vc;varying float s;uniform float h;void main(){vec4 p=viewMatrix*vec4(position,1.);gl_Position=projectionMatrix*p;gl_Position.z-=a.w*gl_Position.w*.0005;float w=a.x*h/-p.z;s=max(w,5.);gl_PointSize=min(s,900.);vc=c*a.y*min(1.,w*w/(s*s)*1.);s=a.z;}',
  hf: 'varying vec3 vc;varying float s;uniform float k;void main(){vec2 q=gl_PointCoord*2.-1.;float r2=dot(q,q);if(r2>1.)discard;float e=1.-r2;gl_FragColor=vec4(vc*k*(pow(1.+r2*s,-1.5)*e*e),0.);}'
};
