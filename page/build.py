"""python3 build.py     head.html + body.html + app.js + gl.part.js + text.js -> ../docs/"""
import numpy as np,json,zlib,base64
g=json.load(open('../docs/geom.json'));P=np.frombuffer(zlib.decompress(base64.b64decode(g['P'])),'i2').reshape(-1,3)/100
near=lambda x,y,z:int(((P-[x-53.6,y-113.4,z])**2).sum(1).argmin())
tg={'80':near(82,111,142.3),'79':near(83.836,121.51,142.3),'58':near(29.3,118.8,142.3),'61':near(29.3,109.6,142.3)}
js=open('app.js').read().replace('//GL',open('gl.part.js').read()).replace('TAGS_JSON',json.dumps({k:v for k,v in tg.items()}))
js=js.replace("const dead=S.dead8||(S.dead8=null);",'').replace('return cache[i]={...d,D,','return cache[i]={...d,deadA:dead,D,').replace("s.textContent=name;","s.textContent='Column '+name;")
t=open('text.js').read();L_=json.load(open('../docs/story.json'))['lag'];T_='zero one two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen sixteen seventeen eighteen nineteen'.split();W_=lambda n:T_[n] if n<20 else ['twenty','thirty','forty','fifty'][n//10-2]+('-'+T_[n%10] if n%10 else '');bd=open('body.html').read().replace('@NF@ of our','%s of our'%W_(len(L_)).capitalize()).replace('@NF@',W_(len(L_))).replace('@NE@',W_(sum(q[1] for q in L_)))
open('../docs/index.html','w').write(open('head.html').read()+bd+'<script src="text.js"></script>\n<script>{\n'+js+'\n}</script></body></html>\n');open('../docs/text.js','w').write(t)
print('built ../docs/index.html')
