"""The engine's equations of motion against MuJoCo (relative joint angles, its own recursive algorithm) on 120 random states and forces."""
import json,subprocess,os,numpy as np,mujoco
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAR=[-1,0,0,2,3,0,5,6,1,8,1,10]
JS='''Promise.all([import('./src/core.js'),import('./src/leg.js')]).then(([{createCore},{fill}])=>{const out=[];let s=7;const R=()=>{s=(s*16807)%2147483647;return 2*s/2147483647-1};
for(const limb of ['able','powered'])for(const mass of [60,80,100]){const c=createCore(),A=c.arrays;fill(A.p,c.ix,{mass,height:1.6+mass/500},limb);c.setup();const T=[];for(let k=0;k<20;k++){A.q[0]=0;A.q[1]=1;for(let i=2;i<14;i++){A.q[i]=1.2*R();A.v[i]=6*R()}A.v[0]=A.v[1]=0;for(let i=0;i<14;i++)A.Q[i]=200*R();const q=[...A.q],v=[...A.v],Q=[...A.Q];c.trig();c.solve();T.push({q,v,Q,a:[...A.acc]})}const p=A.p,J=limb=='able'?[0,0]:[p[c.ix.P_JROT]*A.D[12]**2,p[c.ix.P_AJROT]*A.D[13]**2];out.push({seg:{m:[...A.m],I:[...A.I],ca:[...A.ca],cb:[...A.cb],att:[...A.att]},T,J})}console.log(JSON.stringify(out))})'''
def xml(s,J):
    ch={i:[j for j in range(12) if PAR[j]==i] for i in range(12)}; arm={6:J[0],7:J[1]}
    def b(i):
        m,I,a,c,at=[s[k][i] for k in('m','I','ca','cb','att')]
        jn=''.join(f'<joint name="{n}" type="slide" axis="{x}"/>' for n,x in (('x','1 0 0'),('z','0 0 1'))) if i==0 else ''
        return f'<body pos="0 0 {-at}">{jn}<joint name="q{i}" type="hinge" axis="0 -1 0" armature="{arm.get(i,0)}"/><inertial pos="{c} 0 {-a}" mass="{m}" diaginertia="{I} {I} {I}"/>{"".join(b(j) for j in ch[i])}</body>'
    return f'<mujoco><compiler balanceinertia="true"/><option gravity="0 0 -9.81"/><worldbody>{b(0)}</worldbody></mujoco>'
def main():
    D=json.loads(subprocess.run(['node','-e',JS],capture_output=True,text=True,check=True,cwd=HERE).stdout);e=0
    for d in D:
        md=mujoco.MjModel.from_xml_string(xml(d['seg'],d['J']));x=mujoco.MjData(md);S=np.zeros((14,14));ix=lambda n:md.jnt_dofadr[mujoco.mj_name2id(md,mujoco.mjtObj.mjOBJ_JOINT,n)];S[0,ix('x')]=S[1,ix('z')]=1
        for j in range(12):
            k=j
            while k>=0: S[2+j,ix(f'q{k}')]=1;k=PAR[k]
        for t in d['T']:
            x.qpos[:]=np.linalg.solve(S,t['q']);x.qvel[:]=np.linalg.solve(S,t['v']);x.qfrc_applied[:]=S.T@np.array(t['Q']);mujoco.mj_forward(md,x);a=S@x.qacc;e=max(e,np.abs(a-t['a']).max()/np.abs(a).max())
    return float(e)
if __name__=='__main__':
    e=main(); print('largest relative acceleration difference from MuJoCo',e); raise SystemExit(e>1e-9)
