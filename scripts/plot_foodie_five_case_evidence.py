"""Render five frozen evidence maps without changing scientific results.

ReportLab vector drawings: SVG per case, one five-page PDF, PNG via Poppler.
Evidence types describe the cited edge, never a whole-chain causal score.
"""
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path
from reportlab.graphics.shapes import Drawing, Rect, Line, String, Polygon, Circle
from reportlab.graphics import renderPDF, renderSVG
from reportlab.pdfgen import canvas
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.lib.colors import toColor
from PIL import Image, ImageOps, ImageDraw
from pypdf import PdfReader

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'reports/foodie_five_case_figures_20261106'
FIG=OUT/'figures'
PREV=ROOT/'reports/foodie210_evidence_tiers_20261106'
W,H=1400,980
COL={'M':'#147d78','P':'#356ca5','L':'#7853a5','U':'#a76a1f','S':'#586776'}
INK='#172d40'; MUTED='#526373'; BORDER='#d6dfe7'; BG='#f4f7fa'
BOUNDS=[]


def load(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def c(v):return toColor(v)
def text(d,x,y,s,size=14,color=INK,bold=False,anchor='start'):
    font='Helvetica-Bold' if bold else 'Helvetica'
    width=stringWidth(s,font,size)
    assert width < W-40,(s,width)
    left=x if anchor=='start' else x-width/2 if anchor=='middle' else x-width
    assert left>=0 and left+width<=W and 0<=y<=H,(s,left,y,width)
    BOUNDS.append((s,left,y,width,size))
    d.add(String(x,y,s,fontName=font,fontSize=size,fillColor=c(color),textAnchor=anchor))


def wrap(s,width,size=14,bold=False):
    font='Helvetica-Bold' if bold else 'Helvetica';result=[]
    for para in s.split('\n'):
        line=''
        for word in para.split():
            test=(line+' '+word).strip()
            if stringWidth(test,font,size)>width and line:result.append(line);line=word
            else:line=test
        result.append(line)
    return result


def para(d,x,y,s,width,size=14,color=INK,bold=False,leading=None,bottom=0):
    leading=leading or size*1.36
    lines=wrap(s,width,size,bold)
    assert y-(len(lines)-1)*leading>=bottom,(s,y,len(lines),bottom)
    for line in lines:text(d,x,y,line,size,color,bold);y-=leading
    return y


def rect(d,x,y,w,h,fill='white',stroke=BORDER,r=10):
    d.add(Rect(x,y,w,h,rx=r,ry=r,fillColor=c(fill),strokeColor=c(stroke),strokeWidth=1))


def tag(d,x,y,k,label=None):
    d.add(Rect(x,y-4,21,20,rx=4,ry=4,fillColor=c(COL[k]),strokeColor=None))
    text(d,x+10.5,y+1,k,12,'#ffffff',True,'middle')
    if label:text(d,x+29,y+1,label,13,COL[k],True)


def arrow(d,x1,x2,y,k):
    dash=[] if k in ['M','L'] else [5,4] if k=='P' else [2,4]
    d.add(Line(x1,y,x2,y,strokeColor=c(COL[k]),strokeWidth=2,strokeDashArray=dash))
    d.add(Polygon([x2,y,x2-7,y+4,x2-7,y-4],fillColor=c(COL[k]),strokeColor=None))
    tag(d,(x1+x2)/2-10.5,y+15,k)


def box(d,x,y,w,h,title,lines,accent='S'):
    rect(d,x,y,w,h)
    d.add(Rect(x,y+h-5,w,5,fillColor=c(COL[accent]),strokeColor=None))
    text(d,x+15,y+h-31,title,16,INK,True)
    yy=y+h-60
    for s,k in lines:
        if not s:continue
        yy=para(d,x+15,yy,s,w-30,13.2,COL.get(k,INK),leading=18,bottom=y+12)-9
    return yy


def card(d,x,y,w,h,title,body,k):
    rect(d,x,y,w,h,BG)
    if k:tag(d,x+15,y+h-31,k,title)
    else:text(d,x+15,y+h-30,title,13,INK,True)
    return para(d,x+15,y+h-60,body,w-30,13,leading=18,bottom=y+12)


CONFIG={
'rs144204502':dict(letter='A',role='MAIN CASE 1  |  Computational candidate',subtitle='Strong localization; shared-promoter target assignment remains open',
    tf='E2F6 / E2F8; TFDP1-related',others='NFIX; ZIC2. Other E2F regional peaks also occur.',
    occupancy='E2F6, E2F8 and TFDP1 regional ChIP peaks; not allele-specific.',occupancy_code='M',
    target_primary=['TK1','AFMID'],trait='MCV',trait_note='Gene mediation unresolved',
    genetics='FINEMAP: PIP 1.000 in 12 searches. MAC >=20 and >=50 branches; kmax 10/20. Conditional target CS: singleton. Original unfiltered instability remains recorded.',
    external='M: E2F6/E2F8/TFDP1-to-target Perturb-seq pairs: none at q <=0.05. TFDP1 -> TK1 q=0.0965. S: TK1 LCL QTL and AFMID blood QTL remain tissue-specific evidence.',
    limits='Specific E2F identity and TK1 vs AFMID unresolved. Shared promoter and alternative TK1 UTR/RNA mechanisms retained. LCL effects do not establish erythroid effects.',
    genetic_label='MCV: sensitivity PIP 1.000',fp_note='Original FP label: unique_best_TF. Current family competitors retained.',
    claim='Prioritize the E2F-related regulatory interval; retain both TK1 and AFMID.'),
'rs10133795':dict(letter='B',role='MAIN CASE 2  |  Computational candidate',subtitle='Erythroid TF context and sequence predictions converge within a multi-member credible set',
    tf='GATA1 / GATA2; TAL1::GATA1',others='HMBOX1; TRPS1; ZNF652.',
    occupancy='GATA1, GATA2, TAL1 and HMBOX1 regional ChIP; allelic binding untested.',occupancy_code='M',
    target_primary=['HOMEZ','SLC7A8'],trait='MRV',trait_note='Gene mediation unresolved',
    genetics='FINEMAP: PIP 0.780-0.806 in six searches. Conditional CS: 4 (k=1) or 3 (k=2) members. All 6,271 native LD/GWAS records checked. GCTB global Rhat warning retained.',
    external='M: GATA1 -> HOMEZ q=0.549; TAL1 -> SLC7A8 q=0.331. No tested pair at q <=0.05. P: HOMEZ external L2G is modest. U: matched MRV QTL-coloc queries returned no records.',
    limits='GATA-family and gene identities remain unresolved. HOMEZ major coding transcript has low expression; other transcripts contribute. RNF212B and other low-expression links retained.',
    genetic_label='MRV: sensitivity PIP 0.780-0.806',fp_note='Original FP: no_significant_motif. GATA/TAL1 is an allele-rescan hypothesis.',
    claim='Prioritize a GATA/TAL1-related footprint hypothesis; do not uniquely assign HOMEZ.'),
'rs187500777':dict(letter='C',role='MAIN CASE 3  |  Published functional reference',subtitle='Published c-Jun/AP-1 and HK1 promoter evidence; population-trait localization remains incomplete',
    tf='c-Jun / AP-1-related',others='ATF3, BACH1, FOS, FOSL1, JDP2, JUNB, JUND, MAFK, MEIS1.',
    occupancy='Published c-Jun supershift and regional ChIP. AP-1 partner unresolved.',occupancy_code='L',
    target_primary=['HK1'],trait='RC / RP',trait_note='Population-trait mediation unresolved',
    genetics='RC PIP 0.397-0.408; RP 0.346-0.360. Nine searches per trait; target CS also contains rs182898363. MCV remains saturated / numerically unstable; do not pool traits.',
    external='L: K562 reporter, mutant activity ~8% of WT; c-Jun EMSA/supershift and regional ChIP. M: MAFK -> HK1 q=2.85e-5 is a separate total knockdown effect, not c-Jun validation.',
    limits='Published MafK supershift was not observed. Current automated ChIP panel lacks the matching hit; literature supplies c-Jun support. Clinical genotype includes another coding/splice allele.',
    genetic_label='RC / RP: stable, moderate PIP; MCV branch not usable',fp_note='Original FP: no_significant_motif. AP-1 hypotheses added by allele rescan.',
    claim='Recover published functional links while retaining moderate PIP and an unresolved trait mechanism.'),
'rs34651':dict(letter='D',role='SUPPLEMENTARY CONTRAST 1  |  AI context sensitivity',subtitle='Genetic localization is strong; accessibility predictions change sign across tested contexts',
    tf='ZNF800 hypothesis',others='Alternative promoter, transcript and RNA mechanisms remain possible.',
    occupancy='No matching ZNF800 occupancy established in the selected K562 peak panel.',occupancy_code='U',
    target_primary=['TNPO1','FCHO2'],trait='RBCDW',trait_note='Gene mediation unresolved',
    genetics='FINEMAP: PIP 1.000 in nine searches (kmax 10/20/30). Conditional target CS: singleton. Larger-cap region stable; old regional differences and original QC retained.',
    external='S: LCL TNPO1 transcript QTL is not erythroid evidence. L: ZNF800 knockdown affects TNPO1/FCHO2 in bulk RNA; local ATAC change did not pass FDR. M: Perturb-seq pairs not significant.',
    limits='DNase and ATAC predictions cross zero. ZNF800 occupancy at this site remains unconfirmed. Gene-wide knockdown may be indirect; TNPO1/FCHO2 and UTR/RNA alternatives persist.',
    genetic_label='RBCDW: sensitivity PIP 1.000',fp_note='Original FP: ambiguous_TF_family. ZNF800 identity remains a hypothesis.',
    claim='Use as a robustness contrast, not as a confirmed ZNF800-mediated regulatory chain.'),
'rs529511141':dict(letter='E',role='SUPPLEMENTARY CONTRAST 2  |  Genetic QC',subtitle='High target PIP in one search does not establish stable regional fine-mapping',
    tf='GMEB1 hypothesis',others='ATF1; CREB3; CREB3L4; GMEB2; SP140L; ZNF800.',
    occupancy='Matching GMEB1 occupancy / allele-specific binding not established.',occupancy_code='U',
    target_primary=['CCND3'],trait='RC; MCH/MCV',trait_note='MCH/MCV QC unresolved; RC basic screen only',
    genetics='RC PIP 0.272: basic screen only. MCH repeat PIP ~1e-6 to 1. MCV k=30 target PIP=1 does not resolve cross-cap / regional instability. High-PIP MCH/MCV branches not promoted.',
    external='M: No significant exact candidate TF -> CCND3 Perturb-seq support in the fixed family. P: DNase-only rE2G predicts CCND3; TF identity and variant-mediated expression remain unresolved.',
    limits='MCH/MCV QC remains unresolved; RC cannot rescue those branches. ATAC predictions cross zero. UTR/RNA explanations retained. No additional gene link in this frozen network is not proof of exclusivity.',
    genetic_label='RC: PIP 0.272 (basic only); MCH / MCV: unresolved QC',fp_note='Original FP: no_significant_motif. GMEB1 is an allele-rescan hypothesis.',
    claim='Retain as a QC contrast; do not present a high-PIP GMEB1-to-CCND3 causal mechanism.')}


def make(rs,master,rows):
    z=CONFIG[rs];r=master[rs];rr=[x for x in rows if x['rsid']==rs];first=rr[0]
    d=Drawing(W,H)
    rect(d,0,0,W,H,'white','white',0)
    text(d,40,935,z['letter']+'  '+rs,29,INK,True)
    text(d,1360,939,z['role'],12,MUTED,True,'end')
    text(d,40,903,z['subtitle'],16,MUTED)
    for x,k,l in [(40,'M','Measured assay / overlap'),(330,'P','Prediction'),(520,'L','Published functional evidence'),(870,'U','Unresolved'),(1070,'S','Statistical genetics')]:tag(d,x,858,k,l)
    text(d,40,829,'Evidence schematic, not a genomic track. K562 unless a different tissue is stated.',12,MUTED)
    # Direct association bypasses the proposed mechanistic route.
    for x in [147,1275]:d.add(Line(x,770,x,795,strokeColor=c(COL['S']),strokeWidth=1.5,strokeDashArray=[6,4]))
    d.add(Line(147,795,1275,795,strokeColor=c(COL['S']),strokeWidth=1.5,strokeDashArray=[6,4]))
    rect(d,390,785,650,23,'white','white',0)
    text(d,715,792,'S  Direct variant-trait association | '+z['genetic_label'],12,COL['S'],False,'middle')
    # Variant and TF identities are hypotheses, not arrows of proven mediation.
    vk=r['variant_key'].split(':');alleles=vk[2]
    box(d,40,520,215,250,'Variant',[(rs,'S'),('GRCh38 chr'+vk[0]+':\n'+format(int(vk[1]),','),'S'),('REF > ALT: '+alleles,'S'),('Direct overlap with the raw FOODIE footprint.','M'),('No new experiments.','U')])
    tf_note='Published c-Jun support; dimer partner unresolved.' if rs=='rs187500777' else 'Motif compatibility does not identify the bound TF.'
    box(d,310,520,220,250,'Competing TFs',[(z['tf'],'L' if rs=='rs187500777' else 'P'),('Also retained: '+z['others'],'U'),(tf_note,'U')], 'P')
    fp=f"chr{vk[0]}:{first['footprint_start0']}-{first['footprint_end0']}"
    cre=f"chr{vk[0]}:{first['CRE_start0']}-{first['CRE_end0']}"
    box(d,585,520,240,250,'FOODIE / CRE',[(first['footprint_id'],'M'),('FP (BED): '+fp,'M'),('CRE (BED): '+cre,'P'),(z['fp_note'],'P')],'M')
    genes={x['gene']:x for x in rr}
    ordered=z['target_primary']+sorted(set(genes)-set(z['target_primary']))
    lines=[('DNase-only rE2G scores','P')]
    for g in ordered:
        x=genes[g];flag='' if x['target_expressed_both'].lower()=='true' else ' *'
        score=float(x['score']);formatted=f'{score:.6f}' if score>=.99 else f'{score:.3f}'
        lines.append((f"{g}{flag}   {formatted}",'P'))
    lines.append(('* Below the frozen two-replicate expression gate; retained.','U')) if any('*' in a for a,b in lines) else None
    # Denser gene list uses dedicated controlled typography.
    rect(d,880,520,245,250);d.add(Rect(880,765,245,5,fillColor=c(COL['P']),strokeColor=None))
    text(d,895,739,'Competing target genes',16,INK,True)
    yy=713
    for line,k in lines:
        yy=para(d,895,yy,line,215,12.6,COL[k],leading=16,bottom=530)-4
    box(d,1190,520,170,250,'Trait',[(z['trait'],'S'),(z['trait_note'],'U'),('PIP is not a probability of this full chain.','U')],'S')
    arrow(d,263,302,636,'L' if rs=='rs187500777' else 'P')
    arrow(d,538,577,636,z['occupancy_code'])
    arrow(d,833,872,636,'P')
    arrow(d,1133,1182,636,'U')
    # Edge-specific statements avoid transferring occupancy to allelic effects.
    rect(d,40,439,1320,63,BG)
    text(d,55,480,'TF -> footprint:',13,INK,True)
    para(d,173,480,z['occupancy'],620,13,COL[z['occupancy_code']],bottom=452)
    text(d,835,480,'CRE -> Gene:',13,INK,True)
    link=('P: rE2G; L: HK1 promoter reporter only.' if rs=='rs187500777' else 'P: released DNase-only rE2G links.')
    para(d,945,480,link,395,12.6,COL['P'],bottom=452)
    edge_note=('Variant -> TF: L c-Jun binding assay; other TF hypotheses remain P. Gene -> trait: U unresolved.' if rs=='rs187500777' else 'Variant -> TF: P motif perturbation; gene -> trait: U mediation remains unestablished.')
    text(d,55,451,edge_note,12,MUTED)
    # Uniform bottom evidence cards.
    card(d,40,180,300,240,'Genetic evidence / QC',z['genetics'],'S')
    ai=[]
    for endpoint,label in [('DNASE','DNase'),('ATAC','ATAC'),('legnet','LegNet')]:
        lo=float(r[endpoint+'_effect_min']);hi=float(r[endpoint+'_effect_max']);effect=float(r[endpoint+'_primary_effect'])
        ai.append(f"{label}: {effect:+.3f}\nContext range [{lo:+.3f}, {hi:+.3f}]")
    ai_text='\n'.join(ai)+'\n6 contexts/endpoint; 2 model families. DNase/ATAC: log2 ALT/REF; LegNet: native ALT-REF.'
    card(d,355,180,310,240,'AI prediction / context',ai_text,'P')
    card(d,680,180,330,240,'External evidence by assay',z['external'],None)
    card(d,1025,180,335,240,'Unresolved / competing',z['limits'],'U')
    rect(d,40,100,1320,60,'#edf3f8','#edf3f8')
    text(d,55,137,'MANUSCRIPT INTERPRETATION',11,MUTED,True)
    text(d,55,115,z['claim'],14,INK,True)
    text(d,40,76,'All original results and QC retained. Regional ChIP != allelic binding; TF knockdown != variant-mediated regulation.',11,MUTED)
    text(d,40,57,'q: existing expanded K562 candidate-family BH correction. AI intervals: context extrema, not confidence intervals.',11,MUTED)
    source='Sources: frozen 2026-11-06 candidate ledger; latest Chorus main 7f0698e; source keys and citations in figure_ledger.tsv.'
    text(d,40,38,source,10,MUTED)
    text(d,1360,18,'Evidence snapshot 2026-11-06  |  '+z['letter']+' / E',10,MUTED,anchor='end')
    return d


def main():
    masterpath=PREV/'tables/all210_preserved_evidence_tiers.tsv'
    casepath=PREV/'tables/representative_cases.tsv'
    chainpath=OUT/'inputs/five_case_chain_evidence.tsv'
    sources=[masterpath,casepath,chainpath,ROOT/'reports/rs10133795_chain_comparison_20261106/review_zh.md',PREV/'review_zh.md',
             ROOT/'reports/TK1_TNPO1_direction_transcript_20261105/review.md',
             ROOT/'reports/candidate_stability_followup_20261105/TF_branch_literature_review.md',
             ROOT/'reports/rs10133795_chain_comparison_20261106/ld_audit/SUMMARY.json']
    hashes={str(p):sha(p) for p in sources}
    master={r['rsid']:r for r in load(masterpath)};rows=load(chainpath)
    assert len(load(casepath))==5 and set(CONFIG)=={r['rsid'] for r in load(casepath)}
    assert all(master[x]['reference_match'].lower()=='true' for x in CONFIG)
    pdf=FIG/'five_case_evidence_maps.pdf';cv=canvas.Canvas(str(pdf),pagesize=(W,H))
    cv.setTitle('FOODIE: three main cases and two sensitivity contrasts')
    cv.setAuthor('FOODIE manuscript evidence integration')
    ledger=[]
    for rs,z in CONFIG.items():
        d=make(rs,master,rows)
        renderSVG.drawToFile(d,str(FIG/(z['letter']+'_'+rs+'.svg')))
        renderPDF.draw(d,cv,0,0);cv.showPage()
        for edge,status,scope in [('variant_to_trait','S','Statistical association; not gene mediation'),('variant_to_TF','L;P' if rs=='rs187500777' else 'P','Published c-Jun allele binding assay; other TFs retain rescan hypothesis status' if rs=='rs187500777' else 'Allele motif rescan; TF competitors retained'),('TF_to_footprint',z['occupancy_code'],z['occupancy']),('footprint_CRE_overlap','M','Measured raw footprint; coordinates BED; predicted rE2G CRE'),('CRE_to_gene','P;L' if rs=='rs187500777' else 'P','All rE2G targets retained; HK1 published reporter attribution separately' if rs=='rs187500777' else 'Predicted link; not unique gene assignment'),('gene_to_trait','U','Mediation unresolved')]:
            ledger.append(dict(rsid=rs,panel=z['letter'],edge=edge,evidence_class=status,scope=scope,role=z['role'],source_master=str(masterpath),source_detail=str(chainpath),literature_url='https://haematologica.org/article/view/5341' if rs=='rs187500777' else '',original_QC_preserved=True))
    cv.save()
    with (OUT/'figure_ledger.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(ledger[0]),delimiter='\t');w.writeheader();w.writerows(ledger)
    reader=PdfReader(str(pdf));assert len(reader.pages)==5
    for page,rs in zip(reader.pages,CONFIG):
        t=page.extract_text();assert rs in t and 'MANUSCRIPT INTERPRETATION' in t and 'Gene' in t
        assert all(x['gene'] in t for x in rows if x['rsid']==rs)
    subprocess.run(['pdftoppm','-r','110','-png',str(pdf),str(FIG/'page')],check=True)
    thumbs=[]
    for i,(rs,z) in enumerate(CONFIG.items(),1):
        p=FIG/f'page-{i}.png';p.rename(FIG/f"{z['letter']}_{rs}.png")
        im=Image.open(FIG/f"{z['letter']}_{rs}.png").convert('RGB');im.thumbnail((840,588));thumbs.append(im)
    contact=Image.new('RGB',(1700,1814),'#dce4eb')
    for i,im in enumerate(thumbs):contact.paste(im,(10+(i%2)*850,10+(i//2)*598))
    contact.save(FIG/'overview.png')
    for p,h in hashes.items():assert sha(Path(p))==h
    (OUT/'SOURCE_MANIFEST.json').write_text(json.dumps(hashes,indent=2)+'\n')
    (OUT/'VALIDATION.json').write_text(json.dumps(dict(pages=5,SVG_files=5,PNG_files=5,source_hashes_unchanged=True,text_bounds_checked=len(BOUNDS),PDF_text_checks=True,original_QC_overwritten=False,new_experiments=False,visual_review='pending'),indent=2)+'\n')
    print('Created five vector maps and five-page PDF; source hashes unchanged.')


if __name__=='__main__':main()
