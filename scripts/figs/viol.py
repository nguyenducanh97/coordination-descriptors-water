def violin(a,data,pos,color,width=0.7,horiz=False,pts=True,rng=None,box=True,s=6):
    import numpy as np
    data=np.asarray(data); 
    if len(data)>=8:
        vp=a.violinplot([data],positions=[pos],widths=width,vert=not horiz,showextrema=False)
        for b in vp['bodies']: b.set_facecolor(color); b.set_edgecolor('none'); b.set_alpha(0.35)
    if box and len(data)>=3:
        q1,med,q3=np.percentile(data,[25,50,75])
        if horiz: a.add_patch(Rectangle((q1,pos-0.07),q3-q1,0.14,fc='white',ec='#222222',lw=0.5,zorder=3)); a.plot([med,med],[pos-0.07,pos+0.07],color='#222222',lw=1.0,zorder=4)
        else: a.add_patch(Rectangle((pos-0.07,q1),0.14,q3-q1,fc='white',ec='#222222',lw=0.5,zorder=3)); a.plot([pos-0.07,pos+0.07],[med,med],color='#222222',lw=1.0,zorder=4)
    if pts:
        j=(rng.uniform(-0.16,0.16,len(data)) if rng is not None else 0)
        if horiz: a.scatter(data,pos+0.26+j*0.5,s=s,color=color,lw=0,alpha=0.85,zorder=2)
        else: a.scatter(pos+0.26+j*0.5,data,s=s,color=color,lw=0,alpha=0.85,zorder=2)
