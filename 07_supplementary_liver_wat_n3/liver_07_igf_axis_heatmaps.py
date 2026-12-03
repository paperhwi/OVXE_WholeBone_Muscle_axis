from pathlib import Path
import sys,json,hashlib,zipfile
W=Path(__file__).resolve().parent
sys.path[:0]=[str(W.parent/'OVX_GO_GSEA_2026-10-19/.analysis_packages'),str(W.parent/'OVX_Macrogen_Comparison_2026-10-13/.analysis_packages')]
import numpy as np,pandas as pd
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.font_manager import fontManager
from PIL import Image,ImageOps
source=W.parent/'PAPPA2_IGF_Axis_2026-10-26/tables/GSEA_CAMERA_Integrated.csv'
for folder in ['figures','data','qa']:(W/folder).mkdir(exist_ok=True)
for n in ['arial.ttf','arialbd.ttf']:fontManager.addfont('C:/Windows/Fonts/'+n)
plt.rcParams.update({'font.family':'Arial','font.size':18,'text.color':'black','axes.labelcolor':'black','xtick.color':'black','ytick.color':'black','axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.8,'svg.fonttype':'none','pdf.fonttype':42,'savefig.facecolor':'white'})
sids=['GO:0048009','GO:1990314','GO:0008286','GO:0043491','GO:0038202']
names=['IGF receptor signaling','Cellular response to IGF','Insulin receptor signaling','PI3K / AKT signaling','TORC1 signaling']
main=['SE_vs_SC','OVXE_vs_OVXC','OVXC_vs_SC','OVXE_vs_SE']
allpairs=main+['OVXE_vs_SC','OVXC_vs_SE']
spec={'claim':'Liver and TA muscle have different directional IGF-related transcriptional patterns; none of the targeted gene sets is significant after the original BH correction.','visual_form':'tissue-specific NES heatmaps, matching supplied blue-white-peach matrix','metric':'GSEA NES from full signed DESeq2 Wald ranks','unit':'dimensionless NES','direction':'positive=higher-ranked in numerator, negative=lower-ranked in numerator','order':{'tissues':['Liver','TA_muscle'],'sets':sids,'main_contrasts':main,'additional_all_pairs':allpairs},'target_dimensions_inches':[12.5,5.4],'uncertainty':'gene-set significance is annotated by existing BH q, no fabricated interval; n=3/group','annotations':'signed NES to two decimals; original targeted BH105/method retained; no q<0.05 cells','scale':{'min':-3,'center':0,'max':3,'palette':['#91B0BC','#FFFFFF','#E4B791']},'font':'Arial black text','outputs':['2 main individual PNG/SVG','2 all-six-comparison individual PNG/SVG','source data CSV','Python source','ZIP'],'reference':'user-supplied IGF NES heatmap; prepare_appendix.py heatmap geometry'}
(W/'visual_spec.json').write_text(json.dumps(spec,indent=2),encoding='utf-8')
d=pd.read_csv(source)
d=d[(d.method=='R_Wald')&d.tissue.isin(['Liver','TA_muscle'])].copy()
assert len(d)==70 and not d.duplicated(['tissue','contrast','set_id']).any()
assert d.tested.all() and (d.BH_q_targeted_family>=.05).all()
d.to_csv(W/'data/IGF_Liver_TA_All_Contrasts_NES_and_q.csv',index=False)
lookup=d.set_index(['tissue','contrast','set_id'])
cmap=LinearSegmentedColormap.from_list('signed',['#91B0BC','#FFFFFF','#E4B791'])
qa=[]
def plot(tissue,contrasts,kind):
    display='Liver' if tissue=='Liver' else 'TA muscle'
    values=np.array([[lookup.loc[(tissue,c,s)].NES for c in contrasts] for s in sids])
    assert np.isfinite(values).all()
    fig=plt.figure(figsize=(12.5,5.4));ax=fig.add_axes([.32,.25,.57,.58])
    fig.text(.32,.93,display,fontsize=23,color='black',ha='left',va='top')
    im=ax.imshow(values,cmap=cmap,vmin=-3,vmax=3,aspect='auto')
    ax.set_yticks(range(5),names,fontsize=17)
    ax.set_xticks(range(len(contrasts)),[c.replace('_vs_','/\n') for c in contrasts],fontsize=16)
    ax.tick_params(length=0,pad=9)
    for i,s in enumerate(sids):
        for j,c in enumerate(contrasts):
            row=lookup.loc[(tissue,c,s)]
            label=f'{row.NES:+.2f}'+('*' if row.BH_q_targeted_family<.05 else '')
            ax.text(j,i,label,ha='center',va='center',fontsize=17,color='black')
    cb=fig.colorbar(im,cax=fig.add_axes([.925,.32,.013,.39]),ticks=[-3,0,3])
    cb.ax.set_title('NES',fontsize=17,pad=14);cb.ax.tick_params(labelsize=16)
    fig.text(.05,.105,'Positive NES: higher in numerator. Negative NES: lower in numerator. n=3/group.',fontsize=14,color='black')
    fig.text(.05,.045,'All displayed GSEA q>=0.05 (BH across the original 105 targeted tests).',fontsize=14,color='black')
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    for text in fig.findobj(matplotlib.text.Text):
        if not text.get_visible() or not text.get_text():continue
        b=text.get_window_extent(renderer)
        assert text.get_color() in ['black','#000000','k'] and text.get_fontfamily()==['Arial']
        assert b.x0>=-.5 and b.y0>=-.5 and b.x1<=fig.bbox.width+.5 and b.y1<=fig.bbox.height+.5,(tissue,kind,text.get_text())
    name=f'{tissue}_IGF_NES_{kind}'
    for ext in ['png','svg']:fig.savefig(W/'figures'/f'{name}.{ext}',dpi=240)
    ImageOps.grayscale(Image.open(W/'figures'/f'{name}.png')).save(W/'qa'/f'{name}_gray.png')
    pd.DataFrame(values,index=sids,columns=contrasts).to_csv(W/'data'/f'{name}_matrix.csv')
    qa.append({'file':name,'cells':int(values.size),'min_NES':float(values.min()),'max_NES':float(values.max()),'all_values_exactly_from_source':True,'q_annotation_matches_original_family':True,'text_Arial_black':True,'clipping':False})
    plt.close(fig)
for t in ['Liver','TA_muscle']:
    plot(t,main,'Four_Main_Comparisons')
    plot(t,allpairs,'All_Six_Pairwise_Comparisons')
(W/'qa/Figure_QA.json').write_text(json.dumps({'input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'figures':qa,'statistics_recomputed':False},indent=2),encoding='utf-8')
(W/'README.txt').write_text('Rat total-tissue bulk RNA-seq. n=3 per group.\nSC=Sham control; SE=Sham Alcohol; OVXC=OVX control; OVXE=OVX Alcohol.\nTwo main images show Alcohol effects within Sham and OVX, then OVX effects within Control and Alcohol.\nTwo supplemental images include all six pairs among the four groups.\nRows are pathway gene sets, cells are GSEA NES, not mean gene expression, TPM, phosphorylation or individual-group pathway activity.\nCell numerator/denominator labels define relative direction.\nAll statistics reused from the validated 2026-10-26 PAPP-A2 axis analysis: weighted GSEA from full signed Wald ranks, 10,000 gene-set permutations; BH across 5 sets x 3 tissues x 7 contrasts =105 tests per ranking method.\nNone of the displayed sets has BH q<0.05. No new FDR subset correction.\nThe CSV retains NES and both GSEA/CAMERA q for all seven original contrasts in Liver and TA muscle, including interaction.\nNo PowerPoint edited.\n',encoding='utf-8')
with zipfile.ZipFile(W/'IGF_Liver_Muscle_Heatmaps_PNG_SVG_Data_Code.zip','w',zipfile.ZIP_DEFLATED) as z:
    for folder in ['figures','data']:
        for file in (W/folder).iterdir():z.write(file,file.relative_to(W))
    for file in [W/'plot_heatmaps.py',W/'README.txt',W/'visual_spec.json']:z.write(file,file.name)
print(json.dumps(qa,indent=2))
