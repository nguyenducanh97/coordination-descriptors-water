"""Full transparency for VESTA renders: every connected region of background white (outer and enclosed pores) becomes
transparent; small white specks (sphere highlights, H atoms) are kept. Edge pixels get partial alpha (white keyed out)."""
import sys, numpy as np
from PIL import Image
from scipy import ndimage as ndi
def make(src,dst,minarea=400,thr=246):
    im=Image.open(src).convert('RGBA'); a0=np.asarray(im).astype(float)
    rgb=a0[...,:3]*(a0[...,3:4]/255)+255*(1-a0[...,3:4]/255)    # composite on white
    white=(rgb.min(2)>=thr)
    lab,n=ndi.label(white); area=ndi.sum(white,lab,index=np.arange(1,n+1))
    big=np.zeros(n+1,bool); big[1:]=area>=minarea; bg=big[lab]
    # soft edge: pixels next to background get alpha from their distance to white (unpremultiply)
    edge=ndi.binary_dilation(bg,iterations=2)&~bg
    alpha=np.where(bg,0.0,255.0)
    m=rgb.min(2); ae=np.clip((255-m)/ (255-150)*255,0,255)
    alpha=np.where(edge,np.maximum(ae,0),alpha)
    out=rgb.copy()
    k=edge&(alpha>0); A=alpha[k][:,None]/255
    out[k]=np.clip((rgb[k]-255*(1-A))/np.maximum(A,1e-3),0,255)
    res=np.dstack([out,alpha]).astype(np.uint8); Image.fromarray(res,'RGBA').save(dst)
    print(dst,'regions',int(big.sum()),'transparent %.0f%%'%(100*bg.mean()))
if __name__=='__main__':
    for s in sys.argv[1:]: make(s,s.replace('_pa.png','_tr.png'))
