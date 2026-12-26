"""least gap of frame/bridge_rear to every piece of all twelve sections, ankle over its whole travel, knee drive at its ends"""
import sys,os; R=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,''+R+'/analysis/leg2'); sys.path.append(''+R+'/v2')
import frame as F, numpy as np
ME=sys.argv[1] if len(sys.argv)>1 else 'bridge_rear'; A={0:0.,10:-1.27,20:-2.98,-5:.43,-10:.69,-15:.77,-20:.65,-25:.29}; ST={20:14.8,-20:-15.9,-25:-19.9}
br=F.Mod('frame').solid(ME); b=np.array(br.bounding_box()); S=[]; n=0; bad=[]
for m in 'socket knee kdrive adrive spring ankle foot battery boards frame covers loom'.split():
    M=F.Mod(m)
    for i in M.P:
        if i==ME: continue
        for t in M.T(i):
            n+=1; q=M.V(i)@t[:,:3].T+t[:,3]; g=M.P[i]['group']; r=22 if g!='shank' else 4
            if (q.min(0)>b[3:]+r).any() or (q.max(0)<b[:3]-r).any(): continue
            try: S.append((m+'/'+i,g,F.man(M.V(i),M.Z[i+':f'].astype(int)).transform(t)))
            except SystemExit: bad.append(m+'/'+i)
print(n,'pieces of 12 sections looked at,',len(S),'near; open meshes',bad)
rot=lambda o,d,x,z:o.translate((-x,0,-z)).rotate((0,d,0)).translate((x,0,z)); u=np.array([-46+20,0,92-198.]); u/=np.linalg.norm(u); out={}
for a,d in A.items():
    s=np.interp(a,sorted(ST|{0:0}),[(ST|{0:0})[k] for k in sorted(ST|{0:0})]); s=float(s)
    for nm,g,o in S:
        p=o
        if g=='foot': p=rot(o,a if False else -a,0,92)
        elif g=='abody': p=rot(o,d,-20,198)
        elif g=='arod': p=rot(o.translate(tuple(u*s)),d,-20,198)
        elif a and g=='shank': continue
        elif g in('kbody','krod'):
            for k in(-6.1,6.1):
                v=br.min_gap(rot(o,k,-30,308),4.); out[nm]=min(out.get(nm,(9,0)),(round(v,2),f'knee drive {k}'))
        v=br.min_gap(p,4.); out[nm]=min(out.get(nm,(9,0)),(round(v,2),f'ankle {a}'))
for k,v in sorted(out.items(),key=lambda q:q[1][0])[:14]: print(v,k)
