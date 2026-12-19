"""Schematic node cell and the exact leading displacement, not a finite-index design."""
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Ellipse
from math import pi,cos

mpl.rcParams.update({"font.family":"DejaVu Sans","pdf.fonttype":42})
ink,blue,teal,gold="#152F49","#246092","#06746A","#A13F21"
fig=plt.figure(figsize=(10,3.04))
fig.text(.035,.90,"Standing wave in one node cell",fontsize=13,color=ink,weight="bold")
fig.text(.56,.90,"First change of radius",fontsize=13,color=ink,weight="bold")
ax=fig.add_axes([.035,.18,.465,.62])
ax.set(xlim=(-2.12,2.12),ylim=(-.94,.94),aspect="equal")
ax.set_axis_off()
# z horizontal; distance measured in units of the reciprocal wave number.
for j in range(180):
    z=(j/180-.5)*pi
    ax.axvspan(z,z+pi/180,fc=teal,ec="none",alpha=.04+.13*cos(z))
for v in [-1,1]:
    ax.axvline(v*pi/2,c=ink,ls=(0,(4,3)),lw=1)
    ax.annotate("",(v*.82,0),(v*2.08,0),arrowprops={"arrowstyle":"-|>","lw":2,"color":blue})
    ax.text(v*1.79,.29,"node",ha="center",fontsize=10,color=ink)
ax.plot([-pi/2,pi/2],[0,0],c=teal,lw=.6,zorder=.6)
ax.add_patch(Ellipse((0,0),1.38,1.19,facecolor="white",edgecolor=teal,lw=1.85))
ax.text(0,0,"body",fontsize=11,color=teal,ha="center",va="center")
ax.text(0,.75,"antinode",fontsize=10,color=ink,ha="center")
fig.text(.06,.032,"Geometry only   /   equal waves travel in opposite directions",fontsize=9,color=ink)
ax=fig.add_axes([.589,.235,.36,.52])
x=[i/200 for i in range(201)]
y=[(5*u*u-1)/2 for u in x]
ax.axhline(0,color=ink,lw=.8)
ax.plot(x,y,color=teal,lw=2.2)
ax.fill_between(x,y,0,where=[v>0 for v in y],color=teal,alpha=.13)
ax.fill_between(x,y,0,where=[v<=0 for v in y],color=gold,alpha=.18)
ax.set(xticks=[0,1],xticklabels=["equator","pole"],yticks=[-.5,0,1,2],xlim=(0,1),ylim=(-.6,2.1))
ax.text(.035,1.49,"(5 cos² θ − 1) / 2",fontsize=11,color=ink)
for k in ['right','top']:
    ax.spines[k].set_visible(False)
ax.tick_params(labelsize=9,colors=ink,length=2)
fig.text(.574,.032,"Leading coefficient in 1/n²   /   θ is the polar angle",fontsize=9,color=ink)
fig.savefig("wave.png",dpi=175)
fig.savefig("wave.pdf",metadata={"CreationDate":None,"ModDate":None})
