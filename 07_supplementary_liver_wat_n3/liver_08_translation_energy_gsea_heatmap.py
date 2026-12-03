from pathlib import Path
import sys,json,hashlib,zipfile
W=Path(__file__).resolve().parent;ROOT=W.parent
sys.path[:0]=[str(ROOT/'OVX_GO_GSEA_2026-10-19/.analysis_packages'),str(ROOT/'OVX_Macrogen_Comparison_2026-10-13/.analysis_packages')]
import numpy as np,pandas as pd
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from PIL import Image,ImageOps
for folder in ['figures','data','qa']:(W/folder).mkdir(exist_ok=True)
for n in ['arial.ttf','arialbd.ttf']:fontManager.addfont('C:/Windows/Fonts/'+n)
plt.rcParams.update({'font.family':'Arial','font.size':17,'text.color':'black','axes.labelcolor':'black','xtick.color':'black','ytick.color':'black','axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.8,'svg.fonttype':'none','pdf.fonttype':42,'savefig.facecolor':'white'})
S=ROOT/'OVX_Validated_Update_2026-10-21/tables'
GO=ROOT/'OVX_GO_GSEA_2026-10-19'
terms=[('GO:0002181','Cytoplasmic translation'),('GO:0006412','Translation'),('GO:0006418','tRNA aminoacylation\nfor protein translation'),('GO:0032543','Mitochondrial translation'),('GO:0033108','Mitochondrial respiratory\nchain complex assembly'),('GO:0006119','Oxidative phosphorylation'),('GO:0019395','Fatty acid oxidation'),('GO:0014889','Muscle atrophy'),('GO:0006511','Ubiquitin-dependent protein\ncatabolic process'),('GO:0006094','Gluconeogenesis')]
cells=[('Liver','SE/SC','C01'),('Liver','OVXE/OVXC','C02'),('Bone marrow','SE/SC','C09'),('Bone marrow','OVXE/OVXC','C10'),('TA muscle','SE/SC','C13'),('TA muscle','OVXE/OVXC','C14')]
spec={'claim':'Replace adipose tissue with total bone marrow in the same translation/energy GO panel; preserve original liver and TA values and original q values.','visual_form':'10 GO sets x 6 tissue/contrast NES heatmap','metric':'normalized enrichment score, cleaned original rat GO preranked GSEA','direction':'positive NES enriched toward higher expression in numerator, negative toward lower; both contrasts Alcohol/control','unit':'dimensionless NES','row_order':[t[0] for t in terms],'column_order':cells,'reference':'user-supplied slide 49 heatmap','font':'Arial, black text, English gene-set labels','dimensions_inches':[13.8,7.7],'palette':['#91B0BC','#FFFFFF','#E4B791'],'limits':[-3,0,3],'uncertainty':'existing comparison-wide GSEA FDR q; * q<0.05 and thin black cell outline; no fabricated intervals','NA':'original gene-set size filtering, 15-500 genes in rank','statistical_reanalysis':False,'formats':['PNG 240dpi','SVG','PDF','CSV','Python']}
(W/'visual_spec.json').write_text(json.dumps(spec,indent=2),encoding='utf-8')
sets={f[0]:set(f[2:]) for f in (l.rstrip('\n').split('\t') for l in (GO/'rat_GO_gene_sets_10_1000.gmt').read_text(encoding='utf-8').splitlines())}
index=pd.read_csv(GO/'Comparison_index.csv').set_index('Comparison')
tables={};ranks={};hashes={}
for tissue,contrast,cid in cells:
    file=S/f'{cid}_GO_GSEA_clean_all.csv'
    tables[cid]=pd.read_csv(file).set_index('GO_ID')
    rankfile=S/f'{cid}_GSEA_clean_rank.csv'
    ranks[cid]=set(pd.read_csv(rankfile,dtype={'Gene_ID':str}).Gene_ID)
    assert tables[cid].index.is_unique
    assert index.loc[cid,'Tissue'].lower().replace('_',' ')==tissue.lower().replace('_',' '),(cid,index.loc[cid].to_dict())
    for path in [file,rankfile]:hashes[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest()
v=np.full((10,6),np.nan);q=v.copy();long=[]
for i,(sid,label) in enumerate(terms):
    for j,(tissue,contrast,cid) in enumerate(cells):
        count=len(sets[sid]&ranks[cid])
        if sid in tables[cid].index:
            row=tables[cid].loc[sid];assert 15<=count<=500
            v[i,j]=row.NES;q[i,j]=row.FDR_q
            long.append({'GO_ID':sid,'GO_term':row.GO_term,'display_label':label.replace('\n',' '),'tissue':tissue,'contrast':contrast,'comparison':cid,'NES':row.NES,'FDR_q_original':row.FDR_q,'significant_q05':bool(row.FDR_q<.05),'genes_in_rank_set':count,'ranked_genes':int(row.Ranked_genes),'permutations':int(row.Permutations),'status':'tested','source_csv':str(S/f'{cid}_GO_GSEA_clean_all.csv')})
        else:
            assert not 15<=count<=500,(cid,sid,count)
            long.append({'GO_ID':sid,'GO_term':label.replace('\n',' '),'display_label':label.replace('\n',' '),'tissue':tissue,'contrast':contrast,'comparison':cid,'NES':np.nan,'FDR_q_original':np.nan,'significant_q05':False,'genes_in_rank_set':count,'ranked_genes':len(ranks[cid]),'permutations':1000,'status':'not_tested_size','source_csv':str(S/f'{cid}_GO_GSEA_clean_all.csv')})
# Rounded numbers in the source image must remain unchanged for liver and TA.
expected=np.array([[-1.10,.62,-2.02,-.92],[-1.33,.65,-2.01,-1.72],[-1.58,1.18,-1.66,-2.58],[-.51,.65,-1.33,-2.44],[1.11,.80,-1.66,-2.58],[.74,1.02,-.88,-1.51],[-1.71,1.08,.78,-2.57],[np.nan,np.nan,1.30,1.22],[-.81,-1.51,-1.39,-2.17],[1.76,2.18,1.25,1.00]])
assert np.allclose(np.round(v[:,[0,1,4,5]],2),expected,equal_nan=True)
assert q[1,5]>.05 # Muscle OVX translation must not acquire a significance star.
assert np.isfinite(v).sum()==58 and (q<.05).sum()==13
pd.DataFrame(long).to_csv(W/'data/Translation_Energy_NES_q_Source.csv',index=False)
pd.DataFrame(v,index=[t[0] for t in terms],columns=[t+' '+c for t,c,_ in cells]).to_csv(W/'data/NES_Matrix.csv')
pd.DataFrame(q,index=[t[0] for t in terms],columns=[t+' '+c for t,c,_ in cells]).to_csv(W/'data/Original_q_Matrix.csv')
cmap=LinearSegmentedColormap.from_list('reference_blue_peach',['#91B0BC','#FFFFFF','#E4B791']);cmap.set_bad('#EEEEEE')
qa=[]
def heat(name,cols,title,individual=False):
    fig=plt.figure(figsize=(13.8,7.7));ax=fig.add_axes([.40,.23,.52,.65])
    fig.text(.05,.97,title,fontsize=22,color='black',ha='left',va='top')
    vv=v[:,cols];qq=q[:,cols]
    im=ax.imshow(vv,cmap=cmap,vmin=-3,vmax=3,aspect='auto')
    ax.set_yticks(range(10),[t[1] for t in terms],fontsize=16)
    ax.set_xticks(range(len(cols)),[cells[j][1] for j in cols],fontsize=15)
    if not individual:
        for x,tissue in [(.5,'Liver'),(2.5,'Bone marrow'),(4.5,'TA muscle')]:
            ax.text(x,1.025,tissue,transform=ax.get_xaxis_transform(),ha='center',va='bottom',fontsize=17,color='black')
    ax.tick_params(length=0,pad=10)
    for i in range(10):
        for j in range(len(cols)):
            text='NA' if np.isnan(vv[i,j]) else f'{vv[i,j]:+.2f}'+('*' if qq[i,j]<.05 else '')
            ax.text(j,i,text,ha='center',va='center',fontsize=16,color='black')
            if qq[i,j]<.05:ax.add_patch(Rectangle((j-.5,i-.5),1,1,fill=False,edgecolor='black',lw=.8))
    cb=fig.colorbar(im,cax=fig.add_axes([.945,.34,.012,.42]),ticks=[-3,0,3]);cb.ax.set_title('NES',fontsize=17,pad=14);cb.ax.tick_params(labelsize=16)
    fig.text(.05,.125,'* q<0.05. NA: gene set not tested under original size limits (15-500 genes).',fontsize=14,color='black')
    fig.text(.05,.080,'Cleaned rat GO GSEA, 1,000 gene-set permutations. Original comparison-wide q values retained.',fontsize=14,color='black')
    fig.text(.05,.035,'Muscle atrophy is a GO gene-set label; enrichment in marrow does not establish muscle atrophy.',fontsize=14,color='black')
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    for t in fig.findobj(matplotlib.text.Text):
        if not t.get_visible() or not t.get_text():continue
        b=t.get_window_extent(renderer)
        assert t.get_color() in ['black','#000000','k'] and t.get_fontfamily()==['Arial']
        assert b.x0>=-.5 and b.y0>=-.5 and b.x1<=fig.bbox.width+.5 and b.y1<=fig.bbox.height+.5,(name,t.get_text())
    for ext in ['png','svg','pdf']:fig.savefig(W/'figures'/f'{name}.{ext}',dpi=240)
    ImageOps.grayscale(Image.open(W/'figures'/f'{name}.png')).save(W/'qa'/f'{name}_gray.png')
    qa.append({'figure':name,'cells':int(vv.size),'significant_cells':int((qq<.05).sum()),'NA_cells':int(np.isnan(vv).sum()),'all_text_Arial_black':True,'clipping':False,'original_source_values_preserved':True})
    plt.close(fig)
heat('Translation_Energy_GSEA_Liver_BoneMarrow_TA',list(range(6)),'Translation and energy metabolism GSEA')
for name,cols in [('Liver',[0,1]),('Bone_Marrow',[2,3]),('TA_Muscle',[4,5])]:
    heat(f'Translation_Energy_GSEA_{name}',cols,('Bone marrow' if name=='Bone_Marrow' else 'TA muscle' if name=='TA_Muscle' else 'Liver')+': translation and energy metabolism',True)
(W/'qa/Input_SHA256.json').write_text(json.dumps(hashes,indent=2),encoding='utf-8')
(W/'qa/Figure_QA.json').write_text(json.dumps({'figures':qa,'reference_image_existing_Liver_and_TA_values_match':True,'new_NES_or_q_not_calculated':True,'source_q_zero':'finite permutation estimate, not true probability zero','not_tested':[{k:z[k] for k in ['tissue','contrast','GO_ID','genes_in_rank_set']} for z in long if z['status']=='not_tested_size']},indent=2),encoding='utf-8')
(W/'README.txt').write_text('Translation and energy metabolism GSEA heatmaps.\nRat Macrogen bulk RNA-seq, n=3/group; bone marrow is total marrow.\nAdipose tissue removed; bone marrow added. Existing liver and TA values exactly preserved to displayed 2-decimal precision.\nSC=Sham control, SE=Sham Alcohol, OVXC=OVX control, OVXE=OVX Alcohol.\nNES>0 indicates enrichment toward higher expression in numerator; NES<0 toward lower expression.\n* indicates original GSEA q<0.05 with black cell outline. No re-correction among selected terms.\nSource: 2026-10-21 validated cleaned rat GO GSEA, finite signed vendor Wald/raw p, all eligible genes, set size15-500, weighted GSEA p=1, 1000 gene-set permutations.\nThis is the exact analysis represented by the user reference slide, not the separate 2026-10-22 aging panel or 2026-10-26 targeted IGF analysis.\nOriginal GSEA permutation-based q is retained; not relabeled as a newly calculated BH q. q=0 is a finite-permutation estimate, not true probability zero.\nLiver muscle atrophy is NA due to set overlap below15. Bone marrow muscle atrophy is a GO annotation, not a direct measurement of muscle or marrow atrophy.\nNo new GSEA tests or PPT edits performed.\n',encoding='utf-8')
with zipfile.ZipFile(W/'Translation_Energy_GSEA_PNG_SVG_PDF_Data_Code.zip','w',zipfile.ZIP_DEFLATED) as z:
    for folder in ['figures','data']:
        for file in (W/folder).iterdir():z.write(file,file.relative_to(W))
    for file in [W/'make_heatmap.py',W/'README.txt',W/'visual_spec.json']:z.write(file,file.name)
print(json.dumps(qa,indent=2))
print(pd.DataFrame(long).query("tissue=='Bone marrow'")[['GO_term','contrast','NES','FDR_q_original']].to_string(index=False))
