"""python train/widen.py old.pol new.pol OLD NEW : gives the person's network more inputs. The new ones start with weight 0, so it behaves as before until it learns to use them."""
import sys,numpy as np
a,b,o,n=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); d=open(a,'rb').read(); h=np.frombuffer(d,'i4',4); H=128; k=16
w=np.frombuffer(d,'f4',h[1],k); k2=k+4*(h[1]+h[2]+h[3]+16); mid=d[k+4*h[1]:k2]; m=np.frombuffer(d,'f8',o,k2); v=np.frombuffer(d,'f8',o,k2+8*o); rest=d[k2+16*o:]
w=np.concatenate([w[:o*H],np.zeros((n-o)*H,'f4'),w[o*H:]]); h=h.copy(); h[1]=len(w)
open(b,'wb').write(h.tobytes()+w.tobytes()+mid+np.concatenate([m,np.zeros(n-o)]).tobytes()+np.concatenate([v,np.full(n-o,.25)]).tobytes()+rest)
