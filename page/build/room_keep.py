"""python page/build/room_keep.py FROM TO     makes the room's big numbers small: plate.jpg (light / 2, as sRGB), light.bin (512 x 256 half floats, then the film's table, deflated), room.json"""
import sys,os,json,zlib,hashlib; import numpy as np; from PIL import Image
a,b=sys.argv[1:]; os.makedirs(b,exist_ok=True); R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); p=np.load(a+"/plate.npy").astype("f4")/2; p=np.clip(p,0,1); s=np.where(p<=.0031308,12.92*p,1.055*p**(1/2.4)-.055)
rng=np.random.default_rng(1); Image.fromarray((s*255+rng.random(s.shape)).clip(0,255).astype("u1")).resize((2400,1800),Image.LANCZOS).save(b+"/plate.jpg",quality=86,subsampling=0)
l=np.load(a+"/light.npy").astype("f4"); h,w,_=l.shape; l=l.reshape(h//2,2,w//2,2,3).mean((1,3)); rgba=np.concatenate([l,np.ones((*l.shape[:2],1),"f4")],-1).astype("<f2"); f=np.load(a+"/film.npy"); open(b+"/light.bin","wb").write(zlib.compress(rgba.tobytes()+f.tobytes(),9))
src=open(R+"/v2/shoot.py",encoding="utf8").read(); m=hashlib.md5()
for d in("def hall(","def shopwork(","def lamp("): i=src.index(d); m.update(src[i:src.index("\ndef ",i+5)].encode())
j=json.load(open(a+"/room.json")); j.update(drawn=m.hexdigest(),light=[w//2,h//2],film=f.shape[0],plate_scale=2); json.dump(j,open(b+"/room.json","w"),indent=1); print({q:os.path.getsize(b+"/"+q) for q in os.listdir(b)})
