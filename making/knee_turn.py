"""Turns the knee 0 to 112 degrees on the solids of v2/out and looks for pieces that run into each other.
python making/knee_turn.py [step_deg=2] [modules, default: knee socket kdrive frame covers]
The shank stands still; the thigh turns about the knee axis; the drive follows: body and rod swing on the trunnion, the rod slides to the crank pin.
Counted is overlap that grows by more than 0.5 mm3 over that at 0 degrees. At 2 degrees a point 60 mm out moves 2 mm a step, so use 1 for a last look. Name loom among the modules to have the cables too: they are stiff here, as drawn at 0 degrees, so a cable that must bend shows up as a contact. Without it cables and lace are left out, and so are the balls of the ball screw: they run in a thread that turns under them, which this script does not turn (order/prove.py --moving does).
On a quiet box with the default step it is meant to take about a minute."""
import sys,json,os,time,numpy as np, manifold3d as m3
sys.path.insert(0,os.path.dirname(__file__)+'/../v2'); import layout as L
H=os.path.dirname(os.path.abspath(__file__))+'/../v2/'; O=os.path.join(os.path.expanduser(os.environ.get('V2_OUT','~/v2/out')),''); t0=time.time()
st=float(sys.argv[1]) if len(sys.argv)>1 else 2.; MODS=sys.argv[2:] or ['knee','socket','kdrive','frame','covers']
AX=np.array([0,0,500.]); TR=np.array([L.K_TRUN[0],0,L.K_TRUN[-1]],float); EY=np.array([L.K_EYE[0],0,L.K_EYE[-1]],float)
def ry(a,p):                                   # turn about +y through p
    c,s=np.cos(a),np.sin(a); R=np.array([[c,0,s],[0,1,0],[-s,0,c]]); return np.c_[R,p-R@p]
def man(V,F):
    for d in(4,3,2):
        U,i=np.unique(np.round(V,d),axis=0,return_inverse=True); f=i.reshape(-1)[F]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]
        try: m=m3.Mesh(U.astype('f4'),f.astype('u4')); m.merge(); q=m3.Manifold(m)
        except Exception: continue
        if q.status()==m3.Error.NoError and q.volume()>0: return q
LATE=json.load(open(H+'leaves.json'))['turns_from_deg'] if os.path.exists(H+'leaves.json') else {}      # leaves of the knee shroud: they stand still until the bend reaches their number, then turn with the thigh
P=[]; bad=[]
for M in MODS:
    Z=np.load(O+M+'.npz')
    for p in json.load(open(f'{H}out/{M}.json'))['parts']:
        if (any(w in p['mat'] for w in('braid','cable')) and 'loom' not in MODS) or (M=='kdrive' and p['id'] in('ball','ball_return')): continue
        s=man(Z[p['id']+':v'],Z[p['id']+':f'])
        if s is None: bad.append(M+'/'+p['id']); continue
        for n,t in enumerate(np.array(p['T']).reshape(-1,3,4)):
            q=s.transform(t); b=np.array(q.bounding_box())
            if b[5]>300 and b[2]<720: P.append((f"{M}/{p['id']}[{n}]",f"leaf {LATE[M+'/'+p['id']]:g}" if M+'/'+p['id'] in LATE else p['group'],q))
def pose(deg):
    a=-np.radians(deg); T=ry(a,AX); e=T[:,:3]@EY+T[:,3]; u,v=EY-TR,e-TR; g=np.arctan2(v[0],v[2])-np.arctan2(u[0],u[2]); B=ry(g,TR); D=(np.linalg.norm(v)-np.linalg.norm(u))*v/np.linalg.norm(v); R=B.copy(); R[:,3]+=D
    return dict({f'leaf {n:g}':ry(-np.radians(max(0,deg-n)),AX) for n in set(LATE.values())},thigh=T,kbody=B,krod=R),np.degrees(g),np.linalg.norm(v)-np.linalg.norm(u)
G=['thigh','kbody','krod']+sorted({q[1] for q in P if q[1].startswith('leaf')}); print('groups',{g:sum(q[1]==g for q in P) for g in {q[1] for q in P}},'not closed, left out:',bad or 'none')
DEG=np.arange(0,112.01,st); G4=['shank']+G; PG={g:[(n,m) for n,k,m in P if (k if k in G else 'shank')==g] for g in G4}
ONE={g:m3.Manifold.batch_boolean([m for _,m in PG[g]],m3.OpType.Add) for g in G4}      # each group joined into one body
CO=[(a,b) for n,a in enumerate(G4) for b in G4[n+1:]]
def poses(d): return dict(pose(d)[0],shank=np.eye(3,4))
def detail(W,a,b):
    A=[(n,m.transform(W[a])) for n,m in PG[a]]; B=[(n,m.transform(W[b])) for n,m in PG[b]]; bb=np.array([m.bounding_box() for _,m in B]); o={}
    for n,m in A:
        c=np.array(m.bounding_box())
        for j in np.where((bb[:,:3]<c[3:]).all(1)&(bb[:,3:]>c[:3]).all(1))[0]:
            v=(m^B[j][1]).volume()
            if v>.02: o[n,B[j][0]]=v
    return o
W0=poses(0); R0={q:(ONE[q[0]].transform(W0[q[0]])^ONE[q[1]].transform(W0[q[1]])).volume() for q in CO}; D0={q:detail(W0,*q) for q in CO}
def look(d):
    """all couples of groups at one angle; single pieces are looked up where the common volume grows by more than 0.5"""
    W=poses(d); o=[]
    for q in CO:
        v=(ONE[q[0]].transform(W[q[0]])^ONE[q[1]].transform(W[q[1]])).volume()
        if v-min(R0[q],LOW[q])>.5: o+=[(k,x-D0[q].get(k,0)) for k,x in detail(W,*q).items() if x-D0[q].get(k,0)>.5]
    return d,o
LOW={q:sum(min(x,.5) for x in D0[q].values()) if D0[q] else 0. for q in CO}            # contact that is there at 0 degrees and may go: it must not hide a new one
if __name__=='__main__':
    import multiprocessing as mp
    for d in(60.,112.): _,g,s=pose(d); print(f'{d:.0f} deg: drive swings {g:.2f} deg, rod slides {s:.1f} mm')
    print('overlap at 0 deg between groups:',{'-'.join(q):round(v,1) for q,v in R0.items()},f'{time.time()-t0:.0f} s',flush=True); worst={}
    with mp.get_context('fork').Pool(int(os.environ.get('CPUS',3))) as pool:
        for d,o in pool.imap_unordered(look,DEG[1:]):
            for k,x in o: w=worst.setdefault(k,[d,d,0,0]); w[0]=min(w[0],d); w[1]=max(w[1],d); (x>w[2]) and w.__setitem__(slice(2,4),[x,d])
    for k,w in sorted(worst.items(),key=lambda q:-q[1][2])[:int(os.environ.get('SHOW',60))]: print(f'{k[0]} | {k[1]}: from {w[0]:.0f} to {w[1]:.0f} deg, most {w[2]:.1f} mm3 at {w[3]:.0f}')
    print(f'{len(worst)} pairs run into each other; {len(DEG)} angles, step {st:g} deg, {len(P)} pieces, {time.time()-t0:.0f} s'); sys.exit(bool(worst))
