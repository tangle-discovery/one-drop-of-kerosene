"""Joins the pictures from make_film.py into page/film/. python cut_film.py folder [crf]
folder/land: a picture every 128 ms. folder/landfire: the fire, every 256 ms and smaller; it is enlarged and the pictures between are blends. folder/port and folder/portfire: the same for tall screens."""
import json,pathlib,subprocess,sys,shutil,tempfile
from PIL import Image
S=pathlib.Path(sys.argv[1]); H=pathlib.Path(__file__).parent; O=H/'film'; O.mkdir(exist_ok=True); crf=sys.argv[2] if len(sys.argv)>2 else '42'
M=dict(type='video/webm',stages=[],journey=subprocess.run(['node',str(H/'build.mjs'),'--journey'],capture_output=True,text=True,check=True).stdout.split()[-1])
def seq(d):     # numbered pictures with their readings, in order, no gaps
    n=[int(p.stem) for p in sorted((S/d).glob('*.webp'))] if (S/d).exists() else []; return [(k,S/d/f'{k:04d}.webp',json.loads((S/d/f'{k:04d}.json').read_text())) for k in n]
jobs=[]
for name,FPS,size in (('land',1000/128,(960,600)),('port',1000/128,(390,844))):
    a=seq(name)
    if not a: continue
    T=pathlib.Path(tempfile.mkdtemp()); out=[]; tr=[]
    def put(im,r):
        im=im.convert('RGB'); im=im if im.size==size else im.resize(size,Image.LANCZOS); out.append(im)
        if r[2] not in M['stages']: M['stages'].append(r[2])
        tr.append([r[1],M['stages'].index(r[2]),*r[3:6]])
    f=seq(name+'fire'); first=2*f[0][0] if f else 10**9
    for k,p,r in a:
        assert k==len(out),f'{name} {len(out)} is missing'
        if k>=first: break
        put(Image.open(p),r); last=r
    for k,p,r in f:
        im=Image.open(p).convert('RGB').resize(size,Image.LANCZOS)
        put(Image.blend(out[-1],im,.5),[r[0],(last[1]+r[1])/2,last[2],*[(x+y)/2 for x,y in zip(last[3:6],r[3:6])]])
        put(im,r); last=r
    n=len(out); k=4
    for q,im in enumerate(out): im.save(T/f'{q:04d}.ppm')
    cut=[n*q//k for q in range(k+1)]; P=[subprocess.Popen(['ffmpeg','-y','-loglevel','error','-framerate','7.8125','-start_number',str(cut[q]),'-i',str(T/'%04d.ppm'),'-frames:v',str(cut[q+1]-cut[q]),'-c:v','libvpx-vp9','-pix_fmt','yuv420p','-b:v','0','-crf',crf,'-g','16','-threads','2','-cpu-used','4',str(T/f'{q}.webm')]) for q in range(k)]   # four pieces side by side
    jobs.append((name,FPS,n,tr,T,P,k))
for name,FPS,n,tr,T,P,k in jobs:
    assert not any(q.wait() for q in P); (T/'list').write_text(''.join(f"file '{q}.webm'\n" for q in range(k))); subprocess.run(['ffmpeg','-y','-loglevel','error','-f','concat','-i',str(T/'list'),'-c','copy',str(O/f'{name}.webm')],check=True)
    M[name]=dict(fps=FPS,frames=n,track=tr); print(name,n,'pictures, last',tr[-1],(O/f'{name}.webm').stat().st_size//1000,'kB'); shutil.rmtree(T)
(O/'track.json').write_text(json.dumps(M,separators=(',',':')))
