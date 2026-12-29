// ---------- data ----------
async function inflate(s,T){const b=Uint8Array.from(atob(s),c=>c.charCodeAt(0));const st=new Blob([b]).stream().pipeThrough(new DecompressionStream('deflate'));return new T(await new Response(st).arrayBuffer())}
async function get(u,what){const r=await fetch(u);if(!r.ok)throw Error(r.status);const rd=r.body.getReader(),c=[];let n=0;for(;;){const {done,value}=await rd.read();if(done)break;c.push(value);n+=value.length;note(`Loading ${what}: ${(n/1e6).toFixed(1)} MB`)}return JSON.parse(await new Blob(c).text())}
// ---------- GL ----------
const cv=$('gl'),gl=cv.getContext('webgl2',{antialias:true,preserveDrawingBuffer:false});
if(!gl)note('This browser can’t draw 3D here. The charts below still work.');
const W=256,VS=`#version 300 es
precision highp float;precision highp int;precision highp isampler2D;precision highp usampler2D;
uniform isampler2D P,A,B;uniform usampler2D EM,EI,ET;uniform mat4 M;uniform float f,q;uniform int mode;uniform float frame,cut,peel,lid;uniform vec2 zr;uniform vec3 fog;
out vec3 wp;out vec4 col;out vec2 uv;flat out int kd;
ivec2 at(int i){return ivec2(i%256,i/256);}
vec3 rest(int i){return vec3(texelFetch(P,at(i),0).xyz)*.01;}
vec3 pos(int i){vec3 a=vec3(texelFetch(A,at(i),0).xyz),b=vec3(texelFetch(B,at(i),0).xyz);return rest(i)+mix(a,b,f)*q;}`;
const FS=`#version 300 es
precision highp float;in vec3 wp;in vec4 col;in vec2 uv;flat in int kd;out vec4 o;uniform vec3 fog;uniform int dark;
void main(){if(col.a<.01)discard;vec3 c=col.rgb;if(kd==8){o=vec4(mix(c,fog,smoothstep(.12,.92,length(uv))),1);return;}if(kd!=9){vec3 n=normalize(cross(dFdx(wp),dFdy(wp)));float l=.62+.38*abs(dot(n,normalize(vec3(.35,.8,.5))));c*=l;}
if(kd==5){float w=step(.28,uv.y)*step(uv.y,.8);float m=step(.06,fract(uv.x*2.))*step(fract(uv.x*2.),.94);c=mix(c,vec3(.23,.27,.33)*(dark==1?1.25:1.),w*m*.9);}
o=vec4(c,col.a);}`;
const RAMP=`vec3 heat(float t){vec3 a=vec3(.60,.64,.69),b=vec3(.88,.54,.24),c=vec3(.76,.07,.12),d=vec3(.50,.02,.09);t=clamp((t-60.)/740.,0.,1.);return t<.45?mix(a,b,t/.45):t<.75?mix(b,c,(t-.45)/.3):mix(c,d,(t-.75)/.25);}`;
const VBOX=VS+RAMP+`
layout(location=0) in vec3 c;layout(location=1) in uint e;
void main(){int i=int(e);uvec4 m=texelFetch(EM,at(i),0);uvec4 s=texelFetch(EI,at(i),0);kd=int(s.x);vec3 p=pos(int(m.x)),r=pos(int(m.y)),p0=rest(int(m.x)),r0=rest(int(m.y));vec3 d=r-p;float L=length(d),L0=length(r0-p0);vec3 u=d/max(L,1e-3);vec3 h=abs(u.z)>.8?vec3(1,0,0):vec3(0,0,1);vec3 a=normalize(cross(u,h)),b=cross(a,u);
vec3 x=p+d*c.x+a*c.y*float(s.z)*.01+b*c.z*float(s.y)*.01;if(kd!=0&&kd!=1)x.z-=float(s.y)*.005;wp=x;bool gone=float(s.w)<=frame;float t=float(texelFetch(ET,at(i),0).x)*5.;
col=vec4(heat(t),1);if(kd==0)col.rgb*=.86;if(gone)col.rgb=mix(col.rgb,vec3(.16,.17,.2),.55);float zz=.5*(p0.z+r0.z);bool sol=zr.y<900.;bool ot=zz<zr.x||zz>zr.y;if(ot)col.rgb=mix(col.rgb,fog,.86);else if(sol&&(kd==1||kd==2)&&t<70.)col.rgb=mix(col.rgb,fog,.62);if(sol&&kd==3&&ot||zz>lid)col.a=0.;else if(L>1.35*L0||L<.4*L0||max(p0.y,r0.y)<cut||(gone&&s.w<255u&&L>1.12*L0))col.a=0.;gl_Position=col.a<.01?vec4(2,2,2,1):M*vec4(x,1);}`;
const VLIN=VS+RAMP+`
layout(location=1) in uint e;void main(){int i=int(e);uvec4 m=texelFetch(EM,at(i),0),s=texelFetch(EI,at(i),0);kd=9;int v=gl_VertexID;vec3 p=pos(int(m.x)),r=pos(int(m.y)),p0=rest(int(m.x)),r0=rest(int(m.y));float L=length(r-p),L0=length(r0-p0);wp=v==0?p:r;wp.z-=.35;bool gone=float(s.w)<=frame;float t=float(texelFetch(ET,at(i),0).x)*5.;col=vec4(heat(t)*(t<70.?.8:1.),1);if(gone)col.rgb=vec3(.3,.32,.36);if(p0.z<zr.x||p0.z>zr.y)col.rgb=mix(col.rgb,fog,.88);if(L>1.4*L0||max(p0.y,r0.y)<cut||(gone&&L>1.12*L0))col.a=0.;gl_Position=col.a<.01?vec4(2,2,2,1):M*vec4(wp,1);}`;
const VTRI=VS+`
layout(location=0) in uvec3 n;layout(location=1) in uint k;uniform vec3 tint;void main(){vec3 a=pos(int(n.x)),b=pos(int(n.y)),c=pos(int(n.z)),A0=rest(int(n.x)),B0=rest(int(n.y)),C0=rest(int(n.z));wp=k==0u?a:k==1u?b:c;kd=4;float m=max(length(a-b)/length(A0-B0),max(length(b-c)/length(B0-C0),length(c-a)/length(C0-A0)));col=vec4(tint,1);if(m>1.3||max(A0.y,max(B0.y,C0.y))<cut||A0.z<zr.x||A0.z>zr.y)col.a=0.;gl_Position=col.a<.01?vec4(2,2,2,1):M*vec4(wp,1);}`;
const VQUA=VS+`
layout(location=0) in uvec4 n;uniform vec3 tint;void main(){int g=gl_VertexID;int j=g==0||g==3?0:g==1?1:g==2||g==4?2:3;vec3 p[4]=vec3[4](pos(int(n.x)),pos(int(n.y)),pos(int(n.z)),pos(int(n.w)));vec3 r[4]=vec3[4](rest(int(n.x)),rest(int(n.y)),rest(int(n.z)),rest(int(n.w)));wp=p[j];uv=vec2(j==1||j==2?1.:0.,j>1?1.:0.);kd=5;float m=0.;for(int i=0;i<4;i++){int k=(i+1)%4;m=max(m,length(p[i]-p[k])/length(r[i]-r[k]));}m=max(m,length(p[0]-p[2])/length(r[0]-r[2]));m=max(m,length(p[1]-p[3])/length(r[1]-r[3]));col=vec4(tint,1);if(m>1.35||max(r[0].y,r[1].y)<cut||r[0].z>peel)col.a=0.;gl_Position=col.a<.01?vec4(2,2,2,1):M*vec4(wp,1);}`;
const VGND=`#version 300 es
precision highp float;uniform mat4 M;uniform vec3 tint;out vec3 wp;out vec4 col;out vec2 uv;flat out int kd;void main(){vec2 c=vec2(gl_VertexID%2,gl_VertexID/2)*2.-1.;wp=vec3(c*110.,-37.);kd=8;col=vec4(tint,1);uv=c;gl_Position=M*vec4(wp,1);}`;
function prog(v){const p=gl.createProgram();for(const [t,s] of [[gl.VERTEX_SHADER,v],[gl.FRAGMENT_SHADER,FS]]){const h=gl.createShader(t);gl.shaderSource(h,s);gl.compileShader(h);if(!gl.getShaderParameter(h,gl.COMPILE_STATUS))console.error(gl.getShaderInfoLog(h));gl.attachShader(p,h)}gl.linkProgram(p);const u={};for(const n of ['P','A','B','EM','EI','ET','M','f','q','mode','frame','cut','tint','fog','dark','peel','zr','lid'])u[n]=gl.getUniformLocation(p,n);return{p,u}}
let G,S=null,pr,vao={},tex={},cnt={};
function T(unit,ifm,fm,ty,w,h,d,old){const t=old||gl.createTexture();gl.activeTexture(gl.TEXTURE0+unit);gl.bindTexture(gl.TEXTURE_2D,t);gl.pixelStorei(gl.UNPACK_ALIGNMENT,1);if(old)gl.texSubImage2D(gl.TEXTURE_2D,0,0,0,w,h,fm,ty,d);else{gl.texImage2D(gl.TEXTURE_2D,0,ifm,w,h,0,fm,ty,d);for(const k of [gl.TEXTURE_MIN_FILTER,gl.TEXTURE_MAG_FILTER])gl.texParameteri(gl.TEXTURE_2D,k,gl.NEAREST)}return t}
const rows=n=>Math.ceil(n/W);
function rgba16(src,n,planar,off=0){const o=new Int16Array(rows(n)*W*4);for(let i=0;i<n;i++)for(let c=0;c<3;c++)o[4*i+c]=planar?src[off+c*n+i]:src[3*i+c];return o}
async function initGeom(file,what){const g=await get(file,what);const G={n:g.n,ne:g.ne,nt:g.nt,nq:g.nq};G.P=await inflate(g.P,Int16Array);G.em=await inflate(g.em,Uint16Array);G.kind=await inflate(g.kind,Uint8Array);G.size=await inflate(g.size,Uint8Array);G.tris=await inflate(g.tris,Uint16Array);G.quads=await inflate(g.quads,Uint16Array);
if(!gl)return;const vao={},tex={},cnt={};pr=pr||{box:prog(VBOX),lin:prog(VLIN),tri:prog(VTRI),qua:prog(VQUA),gnd:prog(VGND)};
tex.P=T(0,gl.RGBA16I,gl.RGBA_INTEGER,gl.SHORT,W,rows(g.n),rgba16(G.P,g.n,false));const z=new Int16Array(rows(g.n)*W*4);tex.A=T(1,gl.RGBA16I,gl.RGBA_INTEGER,gl.SHORT,W,rows(g.n),z);tex.B=T(2,gl.RGBA16I,gl.RGBA_INTEGER,gl.SHORT,W,rows(g.n),z);
const e=new Uint16Array(rows(g.ne)*W*2);e.set(G.em);tex.EM=T(3,gl.RG16UI,gl.RG_INTEGER,gl.UNSIGNED_SHORT,W,rows(g.ne),e);G.info=new Uint8Array(rows(g.ne)*W*4);for(let i=0;i<g.ne;i++){G.info[4*i]=G.kind[i];G.info[4*i+1]=G.size[2*i];G.info[4*i+2]=G.size[2*i+1];G.info[4*i+3]=255}tex.EI=T(4,gl.RGBA8UI,gl.RGBA_INTEGER,gl.UNSIGNED_BYTE,W,rows(g.ne),G.info);G.temp=new Uint8Array(rows(g.ne)*W).fill(4);tex.ET=T(5,gl.R8UI,gl.RED_INTEGER,gl.UNSIGNED_BYTE,W,rows(g.ne),G.temp);
const buf=d=>{const b=gl.createBuffer();gl.bindBuffer(gl.ARRAY_BUFFER,b);gl.bufferData(gl.ARRAY_BUFFER,d,gl.STATIC_DRAW)};const cube=[];for(const [a,b,s] of [[1,2,-1],[1,2,1],[2,1,-1],[2,1,1]])for(const [u,w] of [[0,-1],[1,-1],[1,1],[0,-1],[1,1],[0,1]]){const v=[u,0,0];v[a]=s*.5;v[b]=w*.5;cube.push(...v)}
const bx=[],ln=[];for(let i=0;i<g.ne;i++)(G.kind[i]==3?ln:bx).push(i);
vao.box=gl.createVertexArray();gl.bindVertexArray(vao.box);buf(new Float32Array(cube));gl.enableVertexAttribArray(0);gl.vertexAttribPointer(0,3,gl.FLOAT,false,0,0);buf(new Uint32Array(bx));gl.enableVertexAttribArray(1);gl.vertexAttribIPointer(1,1,gl.UNSIGNED_INT,0,0);gl.vertexAttribDivisor(1,1);cnt.box=bx.length;
vao.lin=gl.createVertexArray();gl.bindVertexArray(vao.lin);buf(new Uint32Array(ln));gl.enableVertexAttribArray(1);gl.vertexAttribIPointer(1,1,gl.UNSIGNED_INT,0,0);gl.vertexAttribDivisor(1,1);cnt.lin=ln.length;vao.all=gl.createVertexArray();gl.bindVertexArray(vao.all);buf(new Float32Array(cube));gl.enableVertexAttribArray(0);gl.vertexAttribPointer(0,3,gl.FLOAT,false,0,0);buf(new Uint32Array(g.ne).map((_,i)=>i));gl.enableVertexAttribArray(1);gl.vertexAttribIPointer(1,1,gl.UNSIGNED_INT,0,0);gl.vertexAttribDivisor(1,1);
const tv=new Uint32Array(g.nt*12);for(let i=0;i<g.nt;i++)for(let k=0;k<3;k++){tv.set([G.tris[3*i],G.tris[3*i+1],G.tris[3*i+2],k],(3*i+k)*4)}vao.tri=gl.createVertexArray();gl.bindVertexArray(vao.tri);buf(tv);gl.enableVertexAttribArray(0);gl.vertexAttribIPointer(0,3,gl.UNSIGNED_INT,16,0);gl.enableVertexAttribArray(1);gl.vertexAttribIPointer(1,1,gl.UNSIGNED_INT,16,12);
vao.qua=gl.createVertexArray();gl.bindVertexArray(vao.qua);buf(new Uint32Array(G.quads));gl.enableVertexAttribArray(0);gl.vertexAttribIPointer(0,4,gl.UNSIGNED_INT,0,0);gl.vertexAttribDivisor(0,1);vao.none=gl.createVertexArray();gl.enable(gl.DEPTH_TEST);
return{G,vao,tex,cnt}}
