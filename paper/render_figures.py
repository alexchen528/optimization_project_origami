"""Render paper figures from archived measurements; performs no optimization.

Run: python render_figures.py
Requires NumPy and Matplotlib. Coordinates in geometry-data.npz are in cm and
were reconstructed from the full-precision archived CSV parameters at commit
8e7f631d8f441779c41ca78aa59a046ca2de6b8b using its pinned engine adapter.
"""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

ROOT = Path(__file__).resolve().parent
FIG = ROOT / 'figures'
FIG.mkdir(exist_ok=True)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8,
                     'axes.titlesize': 9, 'axes.labelsize': 8,
                     'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5,
                     'pdf.fonttype': 42, 'ps.fonttype': 42,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'savefig.pad_inches': .025})
BLUE, TEAL, ORANGE, RED = '#356580', '#27877D', '#BC8333', '#AF493B'

def save(fig, name):
    fig.savefig(FIG / (name + '.pdf'), bbox_inches='tight')
    fig.savefig(FIG / (name + '.png'), dpi=220, bbox_inches='tight')
    plt.close(fig)

def read(name):
    return list(csv.DictReader((ROOT / 'data' / name).open()))

# Figure 1: show the three different states of the one-angle winning design.
data = np.load(ROOT / 'data' / 'geometry-data.npz')
fig = plt.figure(figsize=(7.15, 1.78))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1.2, .9], wspace=.11)
faces = data['nonuniform_faces']
for idx, (state, label, color) in enumerate([
        ('flat', '(a) Flat sheet: $\\gamma=0^\\circ$', BLUE),
        ('deploy', '(b) Deployment: $\\gamma=90^\\circ$', TEAL),
        ('fold', '(c) Full closure: $\\gamma=180^\\circ$', ORANGE)]):
    v = data['nonuniform_' + state]
    if state == 'deploy':
        ax = fig.add_subplot(gs[0, idx], projection='3d')
        center = (v.max(0) + v.min(0)) / 2
        q = v - center
        collection = Poly3DCollection(q[faces], facecolors=color, edgecolors='#243640',
                                     linewidths=.45, alpha=.95)
        ax.add_collection3d(collection)
        ax.set_xlim(-30, 30); ax.set_ylim(-27, 27); ax.set_zlim(-20, 20)
        ax.set_box_aspect((60, 54, 40)); ax.view_init(elev=24, azim=-57)
        ax.set_proj_type('ortho'); ax.set_axis_off()
        ax.set_title(label, pad=-5, fontsize=9)
        ax.text2D(.5, -.085, 'Rigid panels; one coordinated motion',
                  transform=ax.transAxes, ha='center', fontsize=7.7)
    else:
        ax = fig.add_subplot(gs[0, idx])
        xy = v[:, :2] - (v[:, :2].max(0) + v[:, :2].min(0)) / 2
        for f in faces:
            ax.add_patch(Polygon(xy[f], facecolor=color, edgecolor='#243640',
                                 lw=.45, alpha=.55 if state == 'fold' else .85))
        if state == 'fold':
            lo, hi = xy.min(0), xy.max(0)
            ax.add_patch(Rectangle(lo, *(hi-lo), fill=False, edgecolor=RED,
                                   linestyle='--', lw=1))
        ax.set_xlim(-30, 30); ax.set_ylim(-27, 27)
        ax.set_aspect('equal'); ax.axis('off')
        ax.set_title(label, pad=5, fontsize=9)
        text = 'Material: 1046.31 cm$^2$' if state == 'flat' else 'Enclosing footprint: 97.93 cm$^2$'
        ax.text(.5, -.085, text, transform=ax.transAxes, ha='center', fontsize=7.7)
fig.subplots_adjust(left=.015, right=.995, bottom=.18, top=.83)
save(fig, 'folding-states')

# Figure 2: common-scale flat and endpoint projections of three saved designs.
fig, axs = plt.subplots(2, 3, figsize=(3.47, 2.18), gridspec_kw={'hspace': .09, 'wspace': .08})
for col, (key, label, color) in enumerate([
        ('uniform', 'Uniform', BLUE), ('nonuniform', 'One angle', TEAL), ('G', 'Offsets G', ORANGE)]):
    for row, state in enumerate(['flat', 'fold']):
        ax = axs[row, col]
        v = data[key+'_'+state][:, :2]
        v = v - (v.max(0)+v.min(0))/2
        for f in data[key+'_faces']:
            ax.add_patch(Polygon(v[f],facecolor=color,edgecolor='#22313A',lw=.28,alpha=.65))
        if row == 1:
            lo, hi = v.min(0), v.max(0)
            ax.add_patch(Rectangle(lo,*(hi-lo),fill=False,edgecolor=RED,ls='--',lw=.8))
        ax.set_xlim(-29,29);ax.set_ylim(-29,29);ax.set_aspect('equal');ax.axis('off')
        if row == 0: ax.set_title(label,fontsize=8,pad=2)
        if row == 1:
            area = np.prod(np.ptp(v,axis=0))
            ax.text(.5,.05,f'{area:.2f} cm$^2$',transform=ax.transAxes,ha='center',fontsize=7.3)
axs[0,0].text(-.10,.5,'Flat',rotation=90,transform=axs[0,0].transAxes,va='center',fontsize=7.5)
axs[1,0].text(-.10,.5,'Folded',rotation=90,transform=axs[1,0].transAxes,va='center',fontsize=7.5)
fig.subplots_adjust(left=.06,right=.99,bottom=.01,top=.91)
save(fig,'geometry-comparison')

# Figure 3: discrete evidence, deliberately without a continuous Pareto line.
fig, axs = plt.subplots(1,2,figsize=(3.47,2.04),gridspec_kw={'width_ratios':[1.4,1],'wspace':.38})
rows = read('coverage-results.csv')
for ax, mesh, ylim in zip(axs,['4x4','4x6'],[(88,101),(66,80)]):
    for r in [r for r in rows if r['mesh']==mesh]:
        mode = r['mode']; x=float(r['required_coverage_percent']);y=float(r['endpoint_cm2'])
        offset = -.15 if mode=='A' else .15
        ax.scatter(x+offset,y,c=BLUE if mode=='A' else RED,
                   marker='o' if mode=='A' else 's',s=26,zorder=3)
        ax.annotate(f'{mode}: {y:.2f}',(x+offset,y),xytext=(0,7 if mode=='A' else -13),
                    textcoords='offset points',ha='center',fontsize=6.8)
    ax.set_title(mesh.replace('x',r'$\times$')+' panels',fontsize=8.5,pad=4)
    ax.set_ylim(*ylim);ax.set_xticks([45,50] if mesh=='4x4' else [50]);
    ax.set_xlim(43.7,51.3) if mesh=='4x4' else ax.set_xlim(48.7,51.3)
    ax.grid(axis='y',alpha=.18);ax.set_xlabel('Coverage floor (%)',labelpad=3)
axs[0].set_ylabel('Endpoint area (cm$^2$)',labelpad=2)
fig.subplots_adjust(left=.13,right=.99,bottom=.23,top=.84)
save(fig,'coverage-modes')

# Figure 4: sampled sensitivity, with threshold witnesses shown explicitly.
rows = read('stopping-results.csv')
fig, axs = plt.subplots(2,1,figsize=(3.47,2.95),sharex=True,gridspec_kw={'hspace':.13})
for did,label,col in [('rffqm_4x6_a_endpoint','A endpoint design',BLUE),
                      ('rffqm_4x6_t2_height_fallback','T2 fallback',RED)]:
    rr = [r for r in rows if r['design_id']==did and
          r['convention']=='perimeter_3deg_plus_epsilon' and float(r['epsilon_degrees'])<=.1]
    rr.sort(key=lambda r:float(r['epsilon_degrees']))
    x=np.array([float(r['epsilon_degrees']) for r in rr])
    for ax,key in zip(axs,['height_cm','area_cm2']):
        ax.plot(x,[float(r[key]) for r in rr],'-o',c=col,lw=1.1,ms=2.7,label=label)
for ax in axs:
    ax.set_xscale('symlog',linthresh=.001,linscale=.8)
    ax.grid(alpha=.16);ax.axvline(.005435986,color=RED,ls=':',lw=.9)
axs[0].axhline(4,color='#444444',ls='--',lw=.9)
axs[0].set_ylim(0,6.2);axs[0].set_ylabel('Fixed height (cm)',labelpad=2)
axs[0].legend(loc='upper left',fontsize=6.8,frameon=False,handlelength=1.5)
axs[0].text(.005435986,6.1,' T2 height limit',ha='left',va='top',fontsize=6.5,color=RED)
axs[1].set_ylabel('Fixed XY (cm$^2$)',labelpad=2);axs[1].set_ylim(65,145)
axs[1].set_xlabel('Added engine shortfall $\\epsilon$ (degrees)',labelpad=2)
axs[1].axvline(.01465903,color='#444444',ls=':',lw=.9)
axs[1].text(.01465903,142,' XY reversal',ha='left',va='top',fontsize=6.5)
axs[1].set_xlim(0,.105);axs[1].set_xticks([0,.001,.01,.1]);
axs[1].set_xticklabels(['0','0.001','0.01','0.1'])
fig.subplots_adjust(left=.16,right=.99,bottom=.16,top=.98)
save(fig,'stopping-sensitivity')
print('Rendered four PDF figures from saved measurements.')
