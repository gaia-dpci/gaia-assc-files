"""Make the figures in docs/img/ used by docs/how_it_works.md.

Requires healpy and matplotlib (not dependencies of the package):
    pip install healpy matplotlib
    python docs/make_figures.py
"""
import os
import numpy as np, healpy as hp, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'img')
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.size':10,'savefig.dpi':130})
cmap=plt.get_cmap('tab20')

def corners(nside,ipix,step=8):
    v=hp.boundaries(nside,ipix,step=step,nest=True)  # (3,4*step)
    th,ph=hp.vec2ang(v.T); ra=np.degrees(ph); dec=90-np.degrees(th)
    return ra,dec

# ---------- fig1: 12 base pixels, level 1 split ----------
m=np.arange(12*64**2)//64**2
hp.mollview(m%12,nest=True,cmap=matplotlib.colors.ListedColormap([cmap(2*i%20) for i in range(12)]),
            cbar=False,title='HEALPix level 0: 12 equal-area base pixels (nested index shown)',min=-.5,max=11.5)
for b in range(12):
    th,ph=hp.pix2ang(1,b,nest=True); hp.projtext(th,ph,str(b),fontsize=14,weight='bold',ha='center',va='center')
for ip in range(48):
    v=hp.boundaries(2,ip,step=20,nest=True); th,ph=hp.vec2ang(v.T)
    hp.projplot(np.r_[th,th[0]],np.r_[ph,ph[0]],'w-',lw=.6)
hp.graticule(dpar=30,dmer=60,alpha=.3)
for ra in (0,90,180,270):
    hp.projtext(np.radians(103),np.radians(ra+8),f'RA {ra}°',fontsize=8,ha='center',color='0.25')
plt.figtext(.5,.06,'White lines: level 1 (each base pixel split into 4). RA = 0° in the centre, increasing to the left.',ha='center',fontsize=9)
plt.savefig(os.path.join(OUT, 'healpix_base_pixels.png'),bbox_inches='tight'); plt.close()

# ---------- fig2: nested ordering inside base pixel 4 ----------
fig,axs=plt.subplots(1,3,figsize=(13,4.6))
base=4
for ax,lvl in zip(axs,(1,2,3)):
    ns=2**lvl; n=4**lvl; ids=base*n+np.arange(n)
    for k,ip in enumerate(ids):
        ra,dec=corners(ns,ip); ra=(ra+180)%360-180
        parent=k//4 if lvl>1 else k
        ax.add_patch(Polygon(np.c_[ra,dec],closed=True,fc=cmap((parent*2)%20),ec='k',lw=.6,alpha=.75))
        th,ph=hp.pix2ang(ns,ip,nest=True); cra=(np.degrees(ph)+180)%360-180; cdec=90-np.degrees(th)
        if lvl<3: ax.text(cra,cdec,str(k),ha='center',va='center',fontsize=12 if lvl==1 else 9,weight='bold')
    th,ph=hp.pix2ang(ns,ids,nest=True); cra=(np.degrees(ph)+180)%360-180; cdec=90-np.degrees(th)
    ax.plot(cra,cdec,'-',color='crimson',lw=1.2 if lvl==3 else 1,alpha=.9)
    ax.plot(cra[0],cdec[0],'o',color='crimson'); ax.plot(cra[-1],cdec[-1],'s',color='crimson')
    ax.set_xlim(48,-48); ax.set_ylim(-46,46); ax.set_aspect('equal')
    ax.set_xlabel('RA (deg)'); ax.set_ylabel('Dec (deg)')
    ax.set_title(f'level {lvl}: {n} pixels' + (' (colour = parent)' if lvl>1 else ''))
fig.suptitle('Nested numbering inside base pixel 4 (index relative to the base pixel). '
             'Red line: pixels in index order, from ● (south corner) to ■ (north corner).',fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'healpix_nested_ordering.png'),bbox_inches='tight'); plt.close()

# ---------- fig3: staircase footprint of an unaligned range ----------
lvl=5; ns=2**lvl; n=4**lvl; b0=base*n
lo,hi=b0+37,b0+600
# decompose into maximal aligned blocks
parts=[];i=lo
while i<=hi:
    k=0
    while i%(4**(k+1))==0 and i+4**(k+1)-1<=hi and k<lvl: k+=1
    parts.append((k,i)); i+=4**k
fig,ax=plt.subplots(figsize=(7,6.2))
for ip in range(b0,b0+n):
    ra,dec=corners(ns,ip,4); ra=(ra+180)%360-180
    ax.add_patch(Polygon(np.c_[ra,dec],closed=True,fc='none',ec='0.85',lw=.4))
cols={0:'#bcd6ee',1:'#9ecae1',2:'#4292c6',3:'#2171b5',4:'#08306b'}
for k,i in parts:
    for ip in range(i,i+4**k):
        ra,dec=corners(ns,ip,4); ra=(ra+180)%360-180
        ax.add_patch(Polygon(np.c_[ra,dec],closed=True,fc=cols[k],ec='none'))
    if k>=1:
        cl=lvl-k; ra,dec=corners(2**cl,i//4**k,6); ra=(ra+180)%360-180
        ax.add_patch(Polygon(np.c_[ra,dec],closed=True,fc='none',ec='w',lw=1.2))
for k,c in cols.items():
    ax.plot([],[],'s',ms=10,color=c,label=(f'single level-{lvl} pixel' if k==0 else f'{4**k} level-{lvl} pixels = one level-{lvl-k} pixel'))
ax.legend(loc='lower left',fontsize=8,framealpha=.9)
ax.set_xlim(48,-48); ax.set_ylim(-46,46); ax.set_aspect('equal'); ax.set_xlabel('RA (deg)'); ax.set_ylabel('Dec (deg)')
ax.set_title(f'A range of consecutive pixel numbers (level {lvl}, {lo-b0}–{hi-b0} in base pixel 4)\n'
             f'= {len(parts)} aligned diamonds of different sizes: one patch with a staircase edge',fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'healpix_range_staircase.png'),bbox_inches='tight'); plt.close()

# ---------- fig4: example file footprint ----------
a=1198654178936661376; b=1747776059948382848; lo12,hi12=a>>35,b>>35
ns=256; sh=2*(12-8)
sel=np.zeros(12*ns*ns); sel[(lo12>>sh):(hi12>>sh)+1]=1
basepix=np.arange(12*ns*ns)//(ns*ns)
img=np.where(sel>0,1.0,0.12*(basepix%2))
hp.mollview(img,nest=True,cmap='Blues',min=0,max=1,cbar=False,rot=(180,0,0),
            title='Footprint of GAIA_DR4_ASSC_PS1_1198654178936661376_1747776059948382848')
for bp in range(12):
    th,ph=hp.pix2ang(1,bp,nest=True); hp.projtext(th,ph,str(bp),fontsize=11,ha='center',va='center',color='0.35')
hp.graticule(dpar=30,dmer=60,alpha=.35)
for ra in (90,180,270,0):
    hp.projtext(np.radians(103),np.radians(ra+8),f'RA {ra}°',fontsize=8,ha='center',color='0.25')
hp.projtext(np.radians(48),np.radians(222),'piece 1\n~3,165 deg²\n(base pixel 2)',fontsize=9,ha='center',color='w',weight='bold')
hp.projtext(np.radians(70),np.radians(330),'piece 2\n~110 deg²\n(base pixel 3)',fontsize=9,ha='left',color='#08306b',weight='bold')
plt.figtext(.5,.06,'RA = 180° in the centre, increasing to the left. Grey numbers: base pixels.',ha='center',fontsize=9)
plt.savefig(os.path.join(OUT, 'example_file_footprint.png'),bbox_inches='tight'); plt.close()
print('ok')
