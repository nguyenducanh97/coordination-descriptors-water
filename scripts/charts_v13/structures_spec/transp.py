"""Trim each *_p.png (and the CAU-10 chain) and make the white background transparent by flood fill from the border,
so that white H atoms inside the structure stay opaque. Writes *_pa.png."""
from PIL import Image, ImageChops, ImageDraw
import glob, numpy as np
from scipy import ndimage
srcs=[(f,f.replace('_p.png','_pa.png')) for f in glob.glob('*_p.png')]
for s,o in srcs:
    im=Image.open(s).convert('RGB'); bb=ImageChops.difference(im,Image.new('RGB',im.size,(255,255,255))).getbbox(); im=im.crop(bb)
    a=np.asarray(im).astype(int); near=(a.min(axis=2)>=246)
    lab,n=ndimage.label(near); border=set(np.unique(np.r_[lab[0],lab[-1],lab[:,0],lab[:,-1]]))-{0}
    bg=np.isin(lab,list(border))
    # soften the edge: pixels next to background that are light get partial alpha
    alpha=np.where(bg,0,255).astype(np.uint8)
    edge=ndimage.binary_dilation(bg)&~bg; light=a.mean(axis=2)
    alpha[edge]=np.clip((255-light[edge])*4,60,255).astype(np.uint8)
    rgba=np.dstack([a.astype(np.uint8),alpha]); Image.fromarray(rgba,'RGBA').save(o); print(o,im.size)
