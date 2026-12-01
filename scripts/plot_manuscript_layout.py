"""Layout-only figures from unchanged published-result CSVs; no experiments.

Run from the public repository root: python -B scripts/plot_manuscript_layout.py
Sources are public CSV/JSON files; no TeX, raw matrices or solver is required.
"""
from pathlib import Path
import csv, hashlib, json, shutil
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'figures'; OUT.mkdir(exist_ok=True)
GRAPHS=[('1138_bus.tar.gz','1138-bus'),('USAir97.tar.gz','US Air'),
        ('bcsstk18.tar.gz','BCS stiffness'),('ca-GrQc.tar.gz','Collaboration')]
BLUE='#0072B2'; GRAY='#737D86'; INK='#20252B'; ORANGE='#B55700'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.labelsize':8.5,
 'xtick.labelsize':8,'ytick.labelsize':8,'pdf.fonttype':42,'ps.fonttype':42})

def load(stem, target):
 original=OUT/(stem+'.csv')
 local=OUT/(target+'.csv')
 if original.is_file(): shutil.copy2(original,local)
 with local.open(newline='',encoding='utf-8-sig') as f: rows=list(csv.DictReader(f))
 return rows,local

def clean(ax):
 ax.spines[['top','right']].set_visible(False)
 ax.grid(axis='y',color='#E3E6E9',linewidth=.5,zorder=0)
 ax.set_axisbelow(True); ax.tick_params(length=2.5,width=.6)

def save(fig, stem, src, rows, details):
 fig.savefig(OUT/(stem+'.pdf'),facecolor='white',metadata={'Title':stem,'Author':'','Creator':'shared-record-admission compact layout'})
 fig.savefig(OUT/(stem+'.png'),dpi=220,facecolor='white')
 plt.close(fig)
 audit={'purpose':'Layout derivative only; data and scientific interpretation unchanged.',
        'source_csv':src.name,'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),
        'rows':len(rows),'layout':'one row by four graph panels','font_sizes_pt':{'titles':9,'labels':8.5,'ticks':8},
        'figure_inches':[7.1,2.55],'png_dpi':220,'pdf':'vector','script':'scripts/plot_manuscript_layout.py',
        'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'details':details}
 (OUT/(stem+'.provenance.json')).write_text(json.dumps(audit,indent=2),encoding='utf-8')

def search():
 stem='compact_search_bounds'; rows,src=load('search_bounds',stem)
 assert len(rows)==48
 fig,axs=plt.subplots(1,4,figsize=(7.1,2.55),sharey=True)
 fig.subplots_adjust(left=.075,right=.99,top=.77,bottom=.25,wspace=.20)
 for k,((graph,name),ax) in enumerate(zip(GRAPHS,axs)):
  rs=sorted((r for r in rows if r['graph']==graph),key=lambda r:int(r['selected_panel']))
  x=np.array([int(r['selected_panel']) for r in rs]); assert list(x)==list(range(1,13))
  low=np.array([int(r['lower']) for r in rs]); old=np.array([int(r['original_upper']) for r in rs]); new=np.array([int(r['enhanced_upper']) for r in rs])
  assert np.all(low<=new) and np.all(new<=old)
  ax.vlines(x-.28,low,old,color=GRAY,lw=.8,zorder=2); ax.vlines(x+.28,low,new,color=BLUE,lw=.9,zorder=2)
  ax.hlines(low,x-.28,x+.28,color='#9AA3AC',lw=.6,zorder=2)
  ax.scatter(x-.28,old,marker='o',s=14,facecolors='white',edgecolors=GRAY,linewidths=.9,zorder=3)
  ax.scatter(x+.28,new,marker='s',s=14,color=BLUE,zorder=3);ax.scatter(x,low,marker='D',s=12,color=INK,zorder=4)
  ax.set_title(f'({chr(97+k)}) {name}',loc='left',fontsize=9,fontweight='bold',pad=6)
  ax.set(xlim=(.45,12.55),ylim=(0,18),xticks=[1,3,5,7,9,12],yticks=[0,4,8,12,16]); clean(ax)
  if k==0: ax.set_ylabel('Counter-dimension bound')
 fig.supxlabel('Selected panel (1–12)',fontsize=8.5,y=.08)
 handles=[Line2D([],[],ls='',marker='D',color=INK,markersize=3.8,label='Lower bound (unchanged)'),
          Line2D([],[],ls='',marker='o',color=GRAY,markerfacecolor='white',markersize=4,label='Original upper'),
          Line2D([],[],ls='',marker='s',color=BLUE,markersize=3.8,label='Enhanced upper')]
 fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.53,.995),ncol=3,frameon=False,fontsize=8,columnspacing=1.4,handletextpad=.45)
 save(fig,stem,src,rows,'All 48 lower/original-upper/enhanced-upper triplets retained. Original marker and line encodings; displayed x ticks thinned, all panel observations plotted.')

def large():
 stem='compact_large_bounds';rows,src=load('large_bounds',stem);assert len(rows)==41
 fig,axs=plt.subplots(1,4,figsize=(7.1,2.55),sharey=True)
 fig.subplots_adjust(left=.075,right=.99,top=.76,bottom=.25,wspace=.20)
 for k,((graph,name),ax) in enumerate(zip(GRAPHS,axs)):
  rs=sorted((r for r in rows if r['source_archive']==graph),key=lambda r:int(r['selected_panel']))
  x=np.array([int(r['selected_panel']) for r in rs]);low=np.array([int(r['certified_lower_bound']) for r in rs])
  for r in rs: assert int(r['certified_lower_bound'])==max(int(r[f'block_{i}_lower_bound']) for i in range(1,7))
  ax.vlines(x,0,low,color='#AABAC7',lw=1.4,zorder=2);ax.scatter(x,low,color=BLUE,marker='o',s=20,zorder=3)
  for xx,yy in zip(x,low): ax.text(xx,yy+.28,str(yy),ha='center',va='bottom',fontsize=7.7)
  ax.axhline(2,color=ORANGE,ls=(0,(3,2)),lw=.7,zorder=1)
  ax.set_title(f'({chr(97+k)}) {name}\n($n$ = {len(rs)})',loc='left',fontsize=9,fontweight='bold',pad=5)
  ax.set(xlim=(.5,12.5),ylim=(0,10),xticks=([1,3,5] if len(rs)==5 else [1,3,5,7,9,12]),yticks=[0,2,4,6,8,10]);clean(ax)
  if k==0: ax.set_ylabel('Certified lower bound')
  if len(rs)==5: ax.text(8.9,5,'All 5\navailable\n64-row panels',ha='center',va='center',fontsize=8,color=GRAY)
 fig.supxlabel('Selected panel',fontsize=8.5,y=.08)
 save(fig,stem,src,rows,'All 41 six-block maxima retained; all lower-bound annotations and y=2 threshold retained. US Air remains five points on the same 1–12 horizontal scale.')

def schematic_save(fig,stem,source,details):
 fig.savefig(OUT/(stem+'.pdf'),facecolor='white',metadata={'Title':stem,'Author':'','Creator':'shared-record-admission compact layout'})
 fig.savefig(OUT/(stem+'.png'),dpi=220,facecolor='white');plt.close(fig)
 (OUT/(stem+'.source.json')).write_text(json.dumps(source,indent=2),encoding='utf-8')
 audit={'purpose':'Layout-only explanatory schematic derivative. No new experimental observations.',
        'source':stem+'.source.json','source_sha256':hashlib.sha256((OUT/(stem+'.source.json')).read_bytes()).hexdigest(),
        'font_sizes_pt':[8,9,11],'png_dpi':220,'pdf':'vector','script':'scripts/plot_manuscript_layout.py',
        'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'details':details}
 (OUT/(stem+'.provenance.json')).write_text(json.dumps(audit,indent=2),encoding='utf-8')

def trade():
 source=OUT/'shared_records_example.json'
 data=json.loads(source.read_text(encoding='utf-8'));r=data['recorded_example']
 requests=r['requests_one_based'];costs=r['verified_union_sizes']
 assert requests==[[4,6],[5,9],[6,9],[4,5]] and costs==[19,18,16,14] and r['capacity']==16
 blue,orange,green,ink=BLUE,'#D55E00','#00745A','#20303D'
 fig=plt.figure(figsize=(7.1,2.7));ax=fig.add_axes([.04,.08,.43,.84]);ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')
 ax.text(0,1,'(a) Shared records: illustrative example',weight='bold',va='top',fontsize=9)
 for y,label,ids in [(.73,'Row A',('a','b','c')),(.51,'Row B',('b','c','d'))]:
  ax.text(.02,y,label,va='center',weight='bold',color=ink,fontsize=9)
  for j,k in enumerate(ids):
   x=.36+j*.19;ax.add_patch(Rectangle((x,y-.07),.14,.14,edgecolor=blue if k in 'bc' else '#677885',facecolor='#DCEFF7' if k in 'bc' else '#F2F3F4',linewidth=1));ax.text(x+.07,y,k,ha='center',va='center',fontsize=9)
 ax.text(.02,.30,r'Independent charges: $3+3=6$',color=orange,fontsize=9)
 ax.text(.02,.19,r'Exact union: $|\{a,b,c,d\}|=4$',color=green,fontsize=9)
 ax.text(.02,.04,'One resident copy serves both rows.',fontsize=8,color=ink)
 ax=fig.add_axes([.52,.08,.45,.84]);ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')
 ax.text(0,1,'(b) Recorded counterexample: US Air',weight='bold',va='top',fontsize=9)
 ax.text(0,.89,'Cold cache, RCM panel index 5; budget B = 16',fontsize=8)
 for j,s in enumerate(['Request','4','5','6','9','Load']):ax.text([0,.39,.51,.63,.75,.91][j],.77,s,ha='left' if j==0 else 'center',weight='bold',fontsize=8)
 for idx,(s,c) in enumerate(zip(requests,costs)):
  y=.66-idx*.12;col=orange if c>16 else green
  ax.text(0,y,'UVPQ'[idx]+' = {'+','.join(map(str,s))+'}',fontsize=8,color=col)
  for j,k in enumerate([4,5,6,9]):ax.text(.39+j*.12,y,str(int(k in s)),ha='center',fontsize=9,color=ink)
  ax.text(.91,y,str(c),ha='center',weight='bold',color=col,fontsize=9)
 ax.plot([0,1],[.48,.48],color='#A5AFB8',lw=.6)
 ax.text(0,.13,r'$\mathbf{1}_U+\mathbf{1}_V=\mathbf{1}_P+\mathbf{1}_Q$',fontsize=11)
 ax.text(0,.01,'Same total row credit; incompatible decisions.',fontsize=8)
 schematic_save(fig,'compact_shared_records_trade',data,'Original four-request witness and illustrative shared records retained exactly. Compact vertical arrangement; no fonts reduced.')

def workflow():
 fig=plt.figure(figsize=(7.1,2.1));ax=fig.add_axes([.015,.04,.97,.92]);ax.axis('off');ax.set(xlim=(0,1),ylim=(0,1))
 blue,green,orange,ink=BLUE,'#00745A','#D55E00','#20303D'
 def box(x,y,w,h,title,body,color=blue):
  ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.006,rounding_size=.015',linewidth=1,edgecolor=color,facecolor='#F6F9FB',clip_on=False))
  ax.text(x+w/2,y+h-.035,title,ha='center',va='top',weight='bold',fontsize=9,color=color,linespacing=1.0)
  titlelines=title.count('\n')+1
  ax.text(x+w/2,y+h-.035-titlelines*.075-.025,body,ha='center',va='top',fontsize=8,color=ink,linespacing=1.15)
 def arrow(x,y,x2,y2):ax.add_patch(FancyArrowPatch((x,y),(x2,y2),arrowstyle='-|>',mutation_scale=9,linewidth=.9,color='#576875',shrinkA=2,shrinkB=2))
 box(.005,.61,.25,.34,'Physical admission\ncontract','Graph support + row panel\nFixed cache + capacity B')
 box(.005,.05,.25,.43,'Exact ten-row cube\nlabels','1,024 record unions\nMinimal unsafe / maximal\nfeasible masks')
 arrow(.13,.61,.13,.48)
 box(.325,.69,.39,.28,'Certificate lower bounds','Equal-incidence trades: clique for counters;\ndisjoint feasible pairs for refusals')
 box(.325,.36,.39,.28,'Constructive upper bounds','Group unsafe masks; fit LP; integer rounding;\nsplit failed groups',green)
 box(.325,.03,.39,.28,'Information-aware gates','Additive footprints; Hunter pairwise bound;\nexact incidence histogram',orange)
 for y in (.83,.50,.17):
  arrow(.255,.265,.325,y);arrow(.715,y,.775,.50)
 box(.775,.23,.215,.55,'Independent\nverification','Original matrices\nEvery request mask\nSaved witnesses\nStateful API',ink)
 source={'basis':'Explanatory workflow defined from the study and verification stages; not experimental data','original_stage_order':['Physical admission contract','Exact labels on the ten-row cube','Three certificate/construction/comparator branches','Independent verification'],
         'all_original_concepts_retained':['graph support','row panel','fixed cache','capacity B','1024 record unions','minimal unsafe masks','maximal feasible masks','equal-incidence trades','clique counter bound','disjoint feasible-pair refusal bound','group unsafe masks','LP','integer rounding','split failed groups','additive footprints','Hunter pairwise bound','exact incidence histogram','original matrices','every mask','witnesses','stateful API']}
 schematic_save(fig,'compact_certificate_workflow',source,'Horizontal reflow of all original workflow stages and concepts; label fonts 8 and 9pt.')

if __name__=='__main__':
 search();large();trade();workflow();print('Created four layout-only derivatives: original witnesses/workflow, 48 bound triplets and 41 transferred lower bounds.')
