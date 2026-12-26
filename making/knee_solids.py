"""python making/knee_solids.py : plain solids of the knee for making/knee_fe.py, cut out of the text of v2/knee.py: no engraving, no thread grooves. Writes $KNEE_FE (default ~/v2/knee/fe)"""
import sys,os; R=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,R+'/v2'); O=os.path.expanduser(os.environ.get('KNEE_FE','~/v2/knee/fe')); os.makedirs(O,exist_ok=True)
s=open(R+'/v2/knee.py').read(); __file__=R+'/v2/knee.py'
class Q:
    def __getattr__(s,n): return lambda *a,**k:None
s=s.replace('K=Kit("knee")','K=Q()').replace("f=os.path.join(CD,name+","f=os.path.join(CD,'fe',name+")
i=s.index('# bearings and what holds them'); a=s[:i]
a='\n'.join(l for l in a.split('\n') if not l.startswith('for f in both(46.8): shaft-='))
a=a.replace('def thr(z0,z1,r,p=1.,d=.5):','def thr(z0,z1,r,p=1.,d=.5): return [(r-d,z1)]\ndef _thr(z0,z1,r,p=1.,d=.5):')
j=s.index('cp=[(2.,-26.2)'); k=s.index('K.add("crank_pin"'); b0=s.index('# ================================================================ stops'); b1=s.index('K.add("stop_arch"')
src=a+'\n'+s[j:k]+'\n'+s[b0:b1]
src=src.replace('from kit import *','from kit import *\ndef engrave(s,*a,**k): return s')
exec(compile(src,'x','exec'))
for n,q in(('head',head),('shaft',shaft),('crank_pin',cpin)): print(n,q.is_valid,len(q.solids()),round(q.volume/1000,2),'cm3'); export_brep(q.solids()[0],f'{O}/{n}.brep')
g=weld(head,.02,.1).to_mesh(); np.savez(O+'/head.npz',**{'head:v':np.asarray(g.vert_properties)[:,:3],'head:f':np.asarray(g.tri_verts)})          # its skin: knee_fe.py meshes the head from this
