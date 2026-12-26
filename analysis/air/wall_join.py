"""joins both halves to duct_wall.npz; opens the chimney's mouth in grid and triangles where 6a0df59 has air and c4c4d9f the gaiter's floor"""
import numpy as np,os,sys; from scipy import ndimage as nd
B=os.path.expanduser("~/v2/air/"); a,b=np.load("half1.npz"),np.load("half-1.npz"); X,Z=a["X"],a["Z"]; Y=np.arange(-55.75,56,.5); lo=(X[0]-.25,Y[0]-.25,Z[0]-.25); o={}
for k in("W","D","rest","lip"):
    v=np.zeros((len(X),len(Y),len(Z)),bool)
    for q in(b,a): j=np.round((q["Y"]-Y[0])/.5).astype(int); g=(j>=0)&(j<len(Y)); v[:,j[g]]|=q[k][:,g]
    o[k]=v
x,y,z=X[:,None,None],np.abs(Y)[None,:,None],Z[None,None,:]; W=o["W"]; W&=~((abs(x+27)<21)&(abs(z-394.5)<21)&(y>22.3)); W&=~((x>0)&(z>283)&(y<31)); W&=~((z<252)&(x>-15))
L,n=nd.label(W); c=np.bincount(L.ravel()); c[0]=0; W&=c[L]>150; print("wall pieces, cm2 at 1 mm",sorted([round(int(t)/8/100,1) for t in c if t>150])[::-1][:6],"all",round(W.sum()/8/100))
np.savez_compressed("duct_wall.npz",wall=np.packbits(W),air=np.packbits(o["D"]),rest=np.packbits(o["rest"]),lip=np.packbits(o["lip"]),shape=W.shape,lo=np.array(lo),h=.5); del o,W,L
n,p=np.load(B+"ductN/way_0.7.npz"),np.load(B+"duct/way_0.7.npz"); G,P=n["G"].copy(),p["G"]; q=.7; assert np.allclose(n["lo"],p["lo"]) and G.shape==P.shape,(n["lo"],p["lo"],G.shape,P.shape); l=n["lo"]; A=[l[k]+(np.arange(G.shape[k])+.5)*q for k in range(3)]
box=((A[0]>-46)&(A[0]<-12))[:,None,None]&((abs(A[1])>34.5)&(abs(A[1])<49))[None,:,None]&((A[2]>419)&(A[2]<426))[None,None]; m=box&(P==0)&(G>0); print("floor cells taken out",m.sum(),"kinds",np.unique(G[m],return_counts=True)); G[m]=0; np.savez_compressed(B+"lbm/wayW/way_0.7.npz",**{k:(G if k=="G" else n[k]) for k in n.files})
s=np.load(B+"ductN/skin.npz"); v,f,k=s["v"],s["f"].reshape(-1,3),s["k"]; c=v[f].mean(1); i=np.clip(np.floor((c-l)/q).astype(int),0,np.array(G.shape)-1); hit=(nd.binary_dilation(m,iterations=2)&box)[tuple(i.T)]&(np.abs(c[:,2]-422.6)<2.3)&~nd.binary_dilation(P>0)[tuple(i.T)]; print("triangles taken out",hit.sum(),"of",len(f)); np.savez(B+"lbm/wayW/skin.npz",v=v,f=f[~hit],k=k[~hit]); print("skin f shape before",s["f"].shape)
z0,z1=int((374-l[2])/q),int((445-l[2])/q); L,_=nd.label(G[:,:,z0:z1]==0); at=lambda p:L[int((p[0]-l[0])/q),int((p[1]-l[1])/q),int((p[2]-l[2])/q)-z0]; print("box and chimney joined:",[bool(at((-27,t*42,394))==at((-30,t*42,440))) for t in(1,-1)])
r=G[:,:,int((422.5-l[2])/q)]; print("open at z 422.5 in the chimney, cm2 a side",[round(float(((r==0)&((A[0]>-46)&(A[0]<-12))[:,None]&((t*A[1]>35)&(t*A[1]<48))[None]).sum()*q*q/100),2) for t in(1,-1)])
