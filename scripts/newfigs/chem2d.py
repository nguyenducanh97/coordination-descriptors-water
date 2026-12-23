"""Minimal 2D skeletal drawing helpers (mm coordinates on the canvas axes, y down)."""
import numpy as np
from nf import DK
def ring(c,cx,cy,n,r,rot=0,lw=0.8,col=DK):
    a=np.deg2rad(rot+np.arange(n)*360/n-90); P=np.c_[cx+r*np.cos(a),cy+r*np.sin(a)]
    for i in range(n): c.plot([P[i,0],P[(i+1)%n,0]],[P[i,1],P[(i+1)%n,1]],color=col,lw=lw,solid_capstyle='round',zorder=4)
    return P
def inner(c,P,i,j,cx,cy,f=0.78,lw=0.8,col=DK):
    a=P[i]+(np.array([cx,cy])-P[i])*(1-f); b=P[j]+(np.array([cx,cy])-P[j])*(1-f)
    a=a+(b-a)*0.15; b=b-(b-a)*0.15/0.85
    c.plot([a[0],b[0]],[a[1],b[1]],color=col,lw=lw,zorder=4)
def sub(c,P,i,cx,cy,L,label,fs=6.5,lw=0.8,ha=None):
    v=P[i]-np.array([cx,cy]); v=v/np.linalg.norm(v); e=P[i]+v*L
    c.plot([P[i,0],e[0]],[P[i,1],e[1]],color=DK,lw=lw,zorder=4)
    t=e+v*1.2
    c.text(t[0],t[1],label,fontsize=fs,ha=ha or ('left' if v[0]>0.3 else 'right' if v[0]<-0.3 else 'center'),va='center',zorder=5)
def atom(c,p,label,fs=6.5,col=DK,halo=None):
    if halo: c.scatter([p[0]],[p[1]],s=60,color=halo,alpha=0.35,zorder=3,linewidths=0)
    c.text(p[0],p[1],label,fontsize=fs,ha='center',va='center',color=col,zorder=6,bbox=dict(boxstyle='circle,pad=0.08',fc='white',ec='none'))
