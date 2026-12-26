"""The film's shirt: small light specks, where the shorts stood through the cloth, are painted over with the shirt round them. Only spots under 700 dots that lie wholly in the shirt; nothing of the leg can be such a spot.
python person/specks.py MASTER OUT.mp4 [first last]"""
import sys,subprocess,numpy as np
from scipy import ndimage as N
A,O=sys.argv[1:3]; a,b=(int(x) for x in sys.argv[3:5]) if len(sys.argv)>4 else (0,900); W,H=1920,1080
r=subprocess.Popen(["ffmpeg","-v","error","-i",A,"-vf",f"trim=start_frame={a}:end_frame={b},setpts=PTS-STARTPTS","-f","rawvideo","-pix_fmt","rgb24","-"],stdout=subprocess.PIPE)
w=subprocess.Popen(["ffmpeg","-y","-v","error","-f","rawvideo","-pix_fmt","rgb24","-s",f"{W}x{H}","-r","60","-i","-","-c:v","libx264","-preset","veryfast","-crf","8","-pix_fmt","yuv420p",O],stdin=subprocess.PIPE)
def spots(im):
    f=im.astype(np.int16); R,G,B=f[...,0],f[...,1],f[...,2]
    shirt=(B-R>-2)&(R<150)&(B<175); light=(R-B>-4)&(R>70)
    sl,sn=N.label(shirt); big=np.bincount(sl.ravel())>1500; big[0]=False; shirt=N.binary_closing(big[sl],iterations=2)      # the shirt: its large patches, which the arm may part
    lab,n=N.label(light,np.ones((3,3))); m=np.zeros(light.shape,bool); size=np.bincount(lab.ravel(),minlength=n+1)
    for k,s in enumerate(N.find_objects(lab),1):
        if s is None or not 2<=size[k]<700: continue
        q=tuple(slice(max(0,t.start-7),t.stop+7) for t in s); c=lab[q]==k; ring=N.binary_dilation(c,iterations=6)&~N.binary_dilation(c,iterations=2)
        if ring.sum() and shirt[q][ring].mean()>.85: m[q]|=N.binary_dilation(c,iterations=3)
    return m
def fill(im,m):
    lab,n=N.label(m)
    for s in N.find_objects(lab):
        q=tuple(slice(max(0,t.start-12),t.stop+12) for t in s); p=im[q].astype(float); h=m[q]; k=(~h).astype(float)
        g=np.stack([N.gaussian_filter(p[...,c]*k,4)/np.maximum(N.gaussian_filter(k,4),1e-6) for c in range(3)],-1); soft=N.gaussian_filter(h.astype(float),1)[...,None]; soft=np.maximum(soft,h[...,None])
        im[q]=np.clip(p*(1-soft)+g*soft+.5,0,255).astype(np.uint8)
    return im
hits=[]; first=None; V=(slice(330,612),slice(780,1090))
fr=[]; i=a
while True:
    raw=r.stdout.read(W*H*3)
    if len(raw)<W*H*3: break
    im=np.frombuffer(raw,np.uint8).reshape(H,W,3).copy()
    if i<180: fr.append(im); i+=1; continue
    if i<540:
        m=np.zeros((H,W),bool); m[V]=spots(im[V]); hits.append(int(m.sum()))
        if fr:      # the title lies over the first picture: the same spots
            for t in fr: w.stdin.write(fill(t,m).tobytes())
            fr=[]
        im=fill(im,m) if m.any() else im
    w.stdin.write(im.tobytes()); i+=1
w.stdin.close(); w.wait(); print(len(hits),"pictures of the whole man,",sum(h>0 for h in hits),"with specks; dots painted: most",max(hits or [0]),"middle",int(np.median(hits or [0])))
