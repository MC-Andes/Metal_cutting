"""Orthographic side view from material centers. No overlays or tweening."""
from pathlib import Path
import argparse
import subprocess
import numpy as np
from PIL import Image, ImageDraw
import imageio_ffmpeg
from developed import readframe


def plate(n,m):
    y=np.linspace(.0,1.,m).reshape(-1,1,1)
    x=np.linspace(0,1,n).reshape(1,-1,1)
    b=np.array([235,240,243])+(1-y)*8+5*np.sin(x*np.pi)
    return Image.fromarray(np.uint8(b))


def view(p,u,r,dp,bounds,back,factor):
    lo,bot,w,h=bounds
    a,b=back.size
    s=a/w
    def proj(x,y):return (s*(x-lo),b-s*(y-bot))
    im=back.copy()
    d=ImageDraw.Draw(im)
    # Equal-area circular markers. No connectivity across gaps.
    x,y=proj(p['x'],p['y'])
    radii=s*dp*np.sqrt(p['J']/np.pi)
    for xx,yy,xr in zip(x,y,radii):
        d.ellipse((xx-xr,yy-xr,xx+xr,yy+xr),fill=(27,53,74))
        d.ellipse((xx-.9*xr,yy-.96*xr,xx+.84*xr,yy+.71*xr),fill=(65,105,132))
        d.ellipse((xx-.74*xr,yy-.88*xr,xx+.5*xr,yy+.16*xr),fill=(118,155,176))
        d.ellipse((xx-.54*xr,yy-.79*xr,xx+.22*xr,yy-.31*xr),fill=(184,210,220))
    # The relief and rake are tangent to the circular nose. Every bevel
    # is inset into the rigid body. No offset to the simulated boundary.
    x0,y0=u-r,500+r
    def metal(inset,c):
        r0=r-inset
        theta=np.radians(np.linspace(0,-97,64))
        xx=x0+r0*np.cos(theta)
        yy=y0+r0*np.sin(theta)
        xl=lo-2*w
        yl=yy[-1]+(xx[-1]-xl)*np.tan(np.deg2rad(7))
        poly=[proj(xl,bot+h*2),proj(xx[0],bot+h*2)]
        poly.extend(proj(i,j) for i,j in zip(xx,yy))
        poly.append(proj(xl,yl))
        d.polygon(poly,fill=c)
    metal(0,(41,43,48))
    metal(r*.055,(182,121,51))
    metal(r*.135,(246,186,82))
    metal(r*.39,(255,214,139))
    metal(r*.45,(78,75,69))
    metal(r*.53,(47,54,64))
    metal(r*.6,(63,71,81))
    return im.resize((a//factor,b//factor),Image.Resampling.LANCZOS)


def movie(folder,dest,width=1200,scale=3,still=False,exterior=False):
    a=(folder/'inputs').read_text().split()
    h,pp=map(float,a[:2])
    assert float(a[12])==0 and float(a[2])==1 and float(a[8])==10
    end=float(a[9]);R=float(a[11]);n=int(round(end/10))
    bounds=(-75,-55,end+175,(end+175)*.66)
    if n>0:
        ext=[]
        for i in range(n+1):
            p=readframe(folder/f's{i:04d}.csv')
            ext.append((p['x'].min(),p['x'].max(),p['y'].min(),p['y'].max()))
        l,r,b,t=np.array(ext).T
        lo=min(-75,l.min()-65);bot=min(-55,b.min()-55)
        w=max(end+100,r.max()+75)-lo
        bounds=(lo,bot,w,max(t.max()+80-bot,w*.56))
    height=2*int(np.ceil(width*bounds[3]/(2*bounds[2])))
    bounds=(*bounds[:3],bounds[2]*height/width)
    if exterior:
        from skin import Surface
        skin=Surface(bounds,width,height,R,h/pp)
    else:back=plate(width*scale,height*scale)
    def frame(i):
        if exterior:return skin.render(readframe(folder/f's{i:04d}.csv'),i*10)
        return view(readframe(folder/f's{i:04d}.csv'),i*10,R,h/pp,bounds,back,scale)
    if still:
        frame(n).save(dest.with_suffix('.png'))
        return
    print(folder,bounds,width,height,n+1)
    ff=imageio_ffmpeg.get_ffmpeg_exe()
    enc=subprocess.Popen([ff,'-loglevel','error','-y','-f','rawvideo','-pixel_format','rgb24',
        '-video_size',f'{width}x{height}','-framerate','15','-i','-','-an','-c:v','libx264',
        '-crf','12','-pix_fmt','yuv420p','-movflags','+faststart',str(dest.with_suffix('.mp4'))],stdin=subprocess.PIPE)
    # One palette for the complete GIF, designed from three actual frames.
    samples=[frame(i) for i in (0,n//2,n)]
    colors=Image.new('RGB',(width,3*height))
    for j,z in enumerate(samples):colors.paste(z,(0,j*height))
    pal=colors.quantize(192,method=Image.Quantize.MEDIANCUT)
    shots=[]
    for i in range(n+1):
        x=frame(i)
        if i==max(0,n-70):x.save(dest.with_suffix('.png'))
        enc.stdin.write(x.tobytes())
        shots.append(x.quantize(palette=pal,dither=Image.Dither.NONE))
    enc.stdin.close()
    if enc.wait():raise RuntimeError('video')
    shots[0].save(dest.with_suffix('.gif'),save_all=True,append_images=shots[1:],
                  loop=0,duration=[70]*n+[1100],disposal=1,optimize=False)
    assert Image.open(dest.with_suffix('.gif')).n_frames==n+1
    assert imageio_ffmpeg.count_frames_and_secs(str(dest.with_suffix('.mp4')))[0]==n+1


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('dest',type=Path)
    parser.add_argument('--width',type=int,default=1200)
    parser.add_argument('--still',action='store_true')
    parser.add_argument('--exterior',action='store_true')
    a=parser.parse_args()
    movie(a.folder,a.dest,a.width,still=a.still,exterior=a.exterior)
