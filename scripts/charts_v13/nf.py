"""Shared style for the new figures (matches deposit figs/common.py: Liberation Sans or Arial, 6.5-8 pt)."""
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, os, json
from matplotlib.patches import FancyBboxPatch, Rectangle, Circle, Polygon, FancyArrowPatch
from PIL import Image, ImageChops
plt.rcParams.update({'font.family':['Arial','Liberation Sans'],'font.size':6.5,'axes.labelsize':7,'xtick.labelsize':6.5,'ytick.labelsize':6.5,
 'axes.linewidth':0.6,'xtick.major.width':0.6,'ytick.major.width':0.6,'xtick.major.size':2.2,'ytick.major.size':2.2,
 'xtick.direction':'out','ytick.direction':'out','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,
 'mathtext.fontset':'custom','mathtext.rm':'Arial','mathtext.it':'Arial:italic','mathtext.bf':'Arial:bold',
 'axes.edgecolor':'#262626','xtick.color':'#262626','ytick.color':'#262626','text.color':'#000000','axes.labelcolor':'#000000',
 'legend.frameon':False,'legend.fontsize':6.5,'savefig.transparent':False,'axes.labelpad':2,'xtick.major.pad':1.5,'ytick.major.pad':1.5,'lines.linewidth':0.8})
MM=1/25.4; DK='#262626'
ZC={2:'#009E73',3:'#E69F00',4:'#0072B2'}
PANEL_BG='#F4F6FA'
FR='renders/'
MV='renders/'
def fig(w,h):
    f=plt.figure(figsize=(w*MM,h*MM)); f._wh=(w,h); return f
def ax(f,l,t,w,h,**k):
    W,H=f._wh; return f.add_axes([l/W,1-(t+h)/H,w/W,h/H],**k)
def canvas(f):
    a=f.add_axes([0,0,1,1]); a.set_xlim(0,f._wh[0]); a.set_ylim(f._wh[1],0); a.axis('off'); a.set_zorder(-5); return a
def title(c,x,y,letter,text):
    c.text(x,y,letter,fontsize=9,fontweight='bold',va='top',ha='left')
    c.text(x+4.2,y+0.25,text,fontsize=8,fontweight='bold',va='top',ha='left')
def box(c,x,y,w,h,fc=PANEL_BG,ec='none',r=1.5,lw=0.6,z=-4):
    c.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=%g'%r,fc=fc,ec=ec,lw=lw,zorder=z))
def trim(path):
    im0=Image.open(path)
    if im0.mode in ('RGBA','LA','P'):
        im0=im0.convert('RGBA'); w=Image.new('RGBA',im0.size,(255,255,255,255)); w.alpha_composite(im0); im0=w
    im=im0.convert('RGB'); bg=Image.new('RGB',im.size,(255,255,255)); d=ImageChops.difference(im,bg); bb=d.getbbox()
    return im.crop(bb) if bb else im
def img(c,path,x,y,w=None,h=None,z=2,card=False,pad=0.8):
    """place an image (white background kept) with its top-left at (x,y) mm, scaled to width w or height h (mm); fit=both -> contain."""
    if not os.path.exists(path): c.add_patch(Rectangle((x,y),w or 10,h or 10,fc='none',ec='r',lw=0.3)); return
    im=trim(path); ar=im.size[1]/im.size[0]
    cw,ch=w,h
    if w is not None and h is not None:
        if w*ar>h: w=h/ar
        else: h=w*ar
        if card:
            c.add_patch(FancyBboxPatch((x,y),cw,ch,boxstyle='round,pad=0,rounding_size=1.0',fc='white',ec='#D5DAE1',lw=0.4,zorder=z-1))
            x=x+(cw-w)/2; y=y+(ch-h)/2; card=False
    elif w is None: w=h/ar
    else: h=w*ar
    if card: c.add_patch(FancyBboxPatch((x-pad,y-pad),w+2*pad,h+2*pad,boxstyle='round,pad=0,rounding_size=1.0',fc='white',ec='#D5DAE1',lw=0.4,zorder=z-1))
    c.imshow(np.asarray(im),extent=(x,x+w,y+h,y),zorder=z,interpolation='none'); c.set_xlim(0,c.figure._wh[0]); c.set_ylim(c.figure._wh[1],0)
    return (x,y,w,h)
def arrow(c,x0,y0,x1,y1,col=DK,lw=0.7,ms=6,style='-|>',rad=0):
    c.add_patch(FancyArrowPatch((x0,y0),(x1,y1),arrowstyle=style,mutation_scale=ms,color=col,lw=lw,connectionstyle='arc3,rad=%g'%rad,zorder=3))
SD={}
def sd(fig_name,sheet,df):
    SD.setdefault(fig_name,[]).append((sheet,df))
def write_sd(fig_name,path):
    import pandas as pd
    with pd.ExcelWriter(path) as xw:
        rd=[('Source data for %s'%fig_name,)]+[('Sheet "%s"'%s,) for s,_ in SD.get(fig_name,[])]
        pd.DataFrame(rd).to_excel(xw,sheet_name='README',index=False,header=False)
        for s,df in SD.get(fig_name,[]): df.to_excel(xw,sheet_name=s[:31],index=False)

# ---- rich text: plain strings in the PDF, sub/superscripts recorded in a JSON registry ----
import re as _re
SS={}
def M(s):
    """'T_{c}' / 'mol^{−1}' -> plain 'Tc' / 'mol−1'; registers character ranges (sub/sup)."""
    out=''; rng=[]; i=0
    while i<len(s):
        if s[i] in '_^' and i+1<len(s) and s[i+1]=='{':
            j=s.index('}',i); seg=s[i+2:j]; rng.append([len(out),len(seg),'sub' if s[i]=='_' else 'sup']); out+=seg; i=j+1
        else: out+=s[i]; i+=1
    if rng:
        if out in SS and SS[out]!=rng: raise ValueError('conflicting markup for '+out)
        SS[out]=rng
    return out
def write_ss(path,fig=None):
    """registry: plain text -> {r: ranges, ha: horizontal alignment, rot: rotation} (alignment keeps centred labels centred)"""
    out={k:{'r':v,'ha':'left','rot':0} for k,v in SS.items()}
    if fig is not None:
        from matplotlib.text import Text
        ts=list(fig.findobj(Text))
        for a_ in fig.axes: ts+=list(a_.get_xticklabels())+list(a_.get_yticklabels())
        for t in ts:
            s=t.get_text()
            if s in out: out[s]['ha']=t.get_ha(); out[s]['rot']=int(round(t.get_rotation()))
    json.dump(out,open(path,'w',encoding='utf-8'),ensure_ascii=False,indent=0)
def trim_rgba(path):
    im=Image.open(path).convert('RGBA'); bb=im.getchannel('A').getbbox(); return im.crop(bb) if bb else im
def imgA(c,path,x,y,w,h,z=2,anchor='c'):
    """transparent render, fitted inside the w x h mm box at (x,y); anchor c = centred, b = bottom-centred"""
    im=trim_rgba(path); ar=im.size[1]/im.size[0]
    ww,hh=(w,w*ar) if w*ar<=h else (h/ar,h)
    x0=x+(w-ww)/2; y0=y+(h-hh)/2 if anchor=='c' else y+h-hh
    c.imshow(np.asarray(im),extent=(x0,x0+ww,y0+hh,y0),zorder=z,interpolation='none'); c.set_xlim(0,c.figure._wh[0]); c.set_ylim(c.figure._wh[1],0)
    return (x0,y0,ww,hh)
def title2(c,x,y,letter,text):
    c.text(x,y,letter,fontsize=9,fontweight='bold',va='top',ha='left')
    c.text(x+4.2,y+0.25,M(text),fontsize=8,fontweight='bold',va='top',ha='left')
