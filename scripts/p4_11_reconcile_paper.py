"""Reconcile every table in PAPER.md against the artefacts behind it.

`p4_05_verify.py` checks the figures and the prose summaries; this stage checks
the tables. It reads each numbered table out of `reports/phase4/PAPER.md` and
compares every cell against the release table, processed table or committed
summary that cell is supposed to have come from.

The tables are parsed from the document on every run, not from a stored copy.
An earlier form of this script read a snapshot taken during drafting, so a
table edited afterwards would still have been checked in its old shape, and
the renumbering caused by inserting two tables at 7 and 8 went unnoticed for
as long as that snapshot was the input.

Run it from anywhere; paths resolve against the repository root.

    python scripts/p4_11_reconcile_paper.py

Exit status is non-zero if any cell disagrees with its source.
"""

import csv,json,re,os,sys
from collections import Counter,defaultdict
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
PAPER=os.path.join('reports','phase4','PAPER.md')
R=lambda p: list(csv.DictReader(open(p,encoding='utf-8'),delimiter='\t'))
J=lambda p: json.load(open(p,encoding='utf-8'))

def read_tables(path):
    """Every "Table N:" caption mapped to the pipe-table block beside it.

    Captions sit above their tables in this document, so the block is sought
    downwards first and upwards second.
    """
    lines=open(path,encoding='utf-8').read().split('\n')
    out={}
    for i,l in enumerate(lines):
        m=re.match(r'^Table (\d+):',l)
        if not m: continue
        for rng in (range(i+1,min(i+8,len(lines))), range(i-1,max(i-250,-1),-1)):
            blk=None
            for j in rng:
                if lines[j].startswith('|'):
                    a=b=j
                    while a>0 and lines[a-1].startswith('|'): a-=1
                    while b+1<len(lines) and lines[b+1].startswith('|'): b+=1
                    blk=lines[a:b+1]; break
            if blk:
                out[int(m.group(1))]=blk; break
    return out

T=read_tables(PAPER)
FAIL=[];OK=[]
def cells(n):
    if n not in T:
        raise SystemExit('PAPER.md has no Table %d: the numbering has changed '
                         'and this script must be remapped' % n)
    out=[]
    for row in T[n][2:]:
        out.append([c.strip().replace('**','') for c in row.strip().strip('|').split('|')])
    return out
def chk(tag,got,exp,tol=None):
    try:
        ok = abs(float(got)-float(exp)) <= (0.0 if tol is None else tol)
    except (TypeError,ValueError):
        ok = str(got)==str(exp)
    (OK if ok else FAIL).append((tag,got,exp))
def num(s):
    s=s.replace(',','').replace('**','').replace('\u2212','-').replace('+','').replace('%','').replace('\u00d7','').strip()
    m=re.search(r'-?\d+(?:\.\d+)?',s)
    return float(m.group(0)) if m else None

acc=R('data/release/accession_list.tsv'); an=[r for r in acc if r['fate']=='analysed']
rec=R('data/release/reclassification_table.tsv'); mas=R('data/release/master_variant_table.tsv')
mod=R('data/processed/model_dataset.tsv')
met=J('reports/phase4/metrics_summary.json')['label_sets']['primary_tier_A']['schemes']['position_blocks']
cg=J('reports/phase4/circularity_gap.json'); aud=J('reports/phase3/audit_summary.json')
tem=J('reports/phase4/temporal_holdout.json')['label_sets']['primary_tier_A']['cutoffs']
cv=J('reports/phase4/cross_virus.json')
buf=J('reports/phase3/buffered_cv.json')
tp=J('reports/phase3/tier_provenance.json')
leak=J('reports/phase4/temporal_leak.json')['cutoffs']

# ---- T1 curation cascade
# The label is mapped explicitly, and an unmapped row fails. Matching the fate
# name as a substring of the row label looked equivalent and was not: it paired
# only two of the seven rows, and the other five -- including the one that was
# wrong -- went unchecked for as long as that loop was the check.
fates=Counter(r['fate'] for r in acc)
T1MAP={'analysed':'analysed',
       'duplicate of an isolate already counted':'excluded_downstream_filter',
       'no coding sequence extracted':'excluded_no_cds_extracted',
       'laboratory-adapted strain':'excluded_laboratory_strain',
       'every extracted target gene failed quality control':
           'excluded_cds_qc',
       'serial isolate from an already-represented patient':
           'excluded_patient_duplicate',
       'non-human host':'excluded_non_human_host'}
_seen=set()
for c in cells(1):
    v=num(c[1] if len(c)>1 else '')
    lab=c[0].lower().replace('**','').strip()
    k=T1MAP.get(lab)
    chk('T1 row %r is a known fate'%lab[:40],k is not None,True)
    if k:
        chk('T1 %s'%k,v,fates[k]); _seen.add(k)
chk('T1 covers every fate in the released table',
    sorted(_seen),sorted(fates))
chk('T1 sums to the retrieved accessions',sum(fates.values()),1143)

# ---- T2 geography
def cty(r):
    c=r['country'].split(':')[0].strip()
    return 'Russia' if c=='USSR' else c
wc=[r for r in an if r['country'].strip()]
chk('T2 total recorded',len(wc),417)
chk('T2 USA',sum(1 for r in wc if cty(r)=='USA'),350)
chk('T2 not recorded',len(an)-len(wc),182)
chk('T2 HSV1 missing',sum(1 for r in an if r['virus']=='HSV1' and not r['country'].strip()),152)
chk('T2 HSV2 missing',sum(1 for r in an if r['virus']=='HSV2' and not r['country'].strip()),30)

# ---- T3 tiers
tc=Counter(r['evidence_tier'] for r in rec if r['evidence_tier'])
mc=Counter(r['tier'] for r in mod)
for c in cells(3):
    lab=c[0].lower()
    if 'total' in lab:
        chk('T3 total catalogued',num(c[2]),644); chk('T3 total model',num(c[3]),119)
    elif 'engineer' in lab: chk('T3 A cat',num(c[2]),tc['A_engineered']); chk('T3 A model',num(c[3]),mc['A'])
    elif 'lab' in lab: chk('T3 B cat',num(c[2]),tc['B_lab_selected']); chk('T3 B model',num(c[3]),mc['B'])
    elif 'clinical' in lab: chk('T3 C cat',num(c[2]),tc['C_clinical_isolate']); chk('T3 C model',num(c[3]),mc['C'])

# ---- T5 bands / T6 flags
bands=Counter(r['frequency_band'] for r in rec); flags=Counter(r['flag'] for r in rec)
for c in cells(5):
    v=num(c[1]); lab=c[0].lower()
    key={'not observed':'not_observed','singleton':'singleton','rare':'rare',
         'uncommon':'uncommon_polymorphism','common':'common_polymorphism','majority':'majority_allele'}
    for k,kk in key.items():
        if lab.startswith(k): chk('T5 %s'%kk,v,bands[kk]); break
for c in cells(6):
    k=c[0].strip('`'); chk('T6 %s'%k,num(c[1]),flags.get(k))

# ---- T10 selection
sel={(r['virus'],r['gene']):r for r in R('data/processed/selection_by_gene.tsv')}
for c in cells(10):
    m=re.match(r'HSV-(\d) (UL\d+)',c[0])
    if not m: continue
    r=sel[('HSV'+m.group(1),m.group(2))]
    chk('T10 %s pN/pS'%c[0],num(c[1]),float(r['pN_pS']),0.0006)

# ---- T11 hp baseline
hps=J('reports/phase2/hp_baseline_summary.json')
hpb=R('data/processed/hp_baseline.tsv')
for c in cells(11):
    m=re.match(r'HSV-(\d) (UL\d+)',c[0])
    if not m: continue
    k='HSV%s:%s'%(m.group(1),m.group(2))
    e=hps['baseline_carriage'][k]
    chk('T11 %s isolates'%c[0],num(c[1]),e['n_isolates'])
    ncat=sum(1 for r in hpb if r['virus']=='HSV'+m.group(1) and r['gene']==m.group(2))
    chk('T11 %s catalogued subs'%c[0],num(c[2]),ncat)
    chk('T11 %s carriers'%c[0],num(c[3]),e['n_carrying_catalogued_substitution'])

# ---- T12 models
name={'Structure only (forest)':'baseline:structure_only|forest','Structure only (ridge)':'baseline:structure_only|ridge',
 'ESM-2 only (ridge)':'baseline:esm_only|ridge','BLOSUM62 only (forest)':'baseline:blosum_only|forest',
 'Amino-acid properties only (ridge)':'baseline:properties_only|ridge','Frequency only (ridge)':'baseline:frequency_only|ridge',
 'Conservation only (ridge)':'baseline:conservation_only|ridge','BLOSUM62 only (ridge)':'baseline:blosum_only|ridge'}
for c in cells(12):
    k=name.get(c[0])
    if not k: FAIL.append(('T12 unknown row',c[0],'')); continue
    m=met['models'][k]
    chk('T12 %s AP'%c[0],num(c[1]),m['average_precision'],0.0006)
    chk('T12 %s lift'%c[0],num(c[2]),m['ap_lift_over_prevalence'],0.0006)
    chk('T12 %s P@95'%c[0],num(c[3]),m['precision_at_95_recall'],0.0006)
    if 'degenerate' in c[4].lower(): chk('T12 %s degen'%c[0],m['threshold_degenerate'],True)
    else: chk('T12 %s MCC'%c[0],num(c[4]),m['mcc_at_2x'],0.006)

# ---- T13 per gene
gb=met['breakdowns']['gene']
for c in cells(13):
    m=re.match(r'HSV-(\d) (UL\d+)',c[0]); 
    if not m: continue
    k='HSV%s:%s'%(m.group(1),m.group(2)); g=gb[k]
    chk('T13 %s n'%k,num(c[1]),g['n'])
    if 'uninformative' in c[3].lower() or 'undefined' in c[3].lower():
        chk('T13 %s single-class'%k,'best_model_ap' not in g,True)
        chk('T13 %s single-class noted'%k,'single-class' in g.get('note',''),True)
    else:
        chk('T13 %s prev'%k,num(c[2]),g['prevalence'],0.006)
        chk('T13 %s struct'%k,num(c[3]),g['best_model_ap'],0.0006)
        chk('T13 %s freq'%k,num(c[4]),g['frequency_ap'],0.0006)

# ---- T15 temporal
cols={2:'structure',3:'frequency_only',4:'conservation_only',5:'esm_only',6:'full_model'}
cand={'structure':('structure_only','structure_only_forest'),'full_model':('full_model','full_model_forest'),
      'frequency_only':('frequency_only',),'conservation_only':('conservation_only',),'esm_only':('esm_only',)}
for c in cells(15):
    yr=c[0].strip()
    if yr not in tem: continue
    M=tem[yr]['models']
    for i,g in cols.items():
        exp=max(M[x]['ap_lift_over_prevalence'] for x in cand[g] if x in M)
        chk('T15 %s %s'%(yr,g),num(c[i]),exp,0.0006)

# ---- T16 temporal label leak
for c in cells(16):
    yr=c[0].strip()
    if yr not in leak: continue
    e=leak[yr]; arm=e['corrected_arm']
    M='structure_only_forest'
    chk('T16 %s train before'%yr,num(c[1].split('\u2192')[0]),e['n_train'])
    chk('T16 %s train after'%yr,num(c[1].split('\u2192')[1]),arm['n_train'])
    chk('T16 %s committed'%yr,num(c[2]),
        tem[yr]['models'][M]['ap_lift_over_prevalence'],0.0006)
    chk('T16 %s same rows'%yr,num(c[3]),
        arm['same_rows_committed_labels'][M]['ap_lift_over_prevalence'],0.0006)
    chk('T16 %s pre-cutoff'%yr,num(c[4]),
        arm['models'][M]['ap_lift_over_prevalence'],0.0006)
# The prose counts for the primary cut-off.
chk('T16 2012 train with a post-cutoff record',
    leak['2012']['n_train_with_post_cutoff_record'],26)
chk('T16 2012 labels that would flip',
    leak['2012']['n_train_label_would_flip'],1)
chk('T16 2012 without a pre-cutoff record',
    leak['2012']['n_train_without_pre_cutoff_record'],10)

# ---- T17 matched gap
sch={'Position blocks':'position_blocks','Leave-one-gene-out':'leave_one_gene_out'}
mdl={'Structure (ridge)':'structure_only','Structure (forest)':'structure_only_forest',
     'Full (ridge)':'full_model','Full (forest)':'full_model_forest'}
for c in cells(17):
    s=sch.get(c[0]); m=mdl.get(c[1])
    if not s or not m: FAIL.append(('T17 unknown row',c[0]+'/'+c[1],'')); continue
    e=cg['schemes'][s][m]['average_precision']
    chk('T17 %s %s random'%(s,m),num(c[2]),e['random']['mean'],0.0006)
    chk('T17 %s %s matched'%(s,m),num(c[3]),e['matched']['mean'],0.0006)
    chk('T17 %s %s gap'%(s,m),num(c[4]),-e['gap_random_minus_matched'] if False else e['gap_random_minus_matched'],0.0006)

# ---- T18 ESM residualisation
for c in cells(18):
    s=sch.get(c[0])
    if not s: continue
    e=aud[s]['esm_residualised']
    chk('T18 %s alone'%s,num(c[1]),e['esm_alone']['spearman'],0.0006)
    chk('T18 %s resid'%s,num(c[2]),e['esm_alone_residualised']['spearman'],0.0006)

# ---- T19 correlations
pairs={(p['a'],p['b']):p for p in cg['correlation_matrix']['pairs_above_0.5']}
_seen=set()
for c in cells(19):
    a,b=c[0].strip('`'),c[1].strip('`')
    p=pairs.get((a,b),pairs.get((b,a)))
    if p is None: FAIL.append(('T19 unlisted pair',a+'/'+b,'')); continue
    _seen.add((p['a'],p['b']))
    chk('T19 %s/%s'%(a,b),num(c[2]),p['spearman'],0.0011)
    chk('T19 %s/%s rows'%(a,b),num(c[3]) if len(c)>3 else 'no n column',
        p.get('n_complete'))
chk('T19 lists every pair at or above 0.5',sorted(_seen),sorted(pairs))

# ---- T20 buffered position blocks
BUFROW={'Structure only (ridge)':'baseline:structure_only|ridge',
        'Structure only (forest)':'baseline:structure_only|forest',
        'Full model with ESM-2 (ridge)':'staged:stage5_plus_esm|ridge',
        'ESM-2 only (ridge)':'baseline:esm_only|ridge',
        'Frequency only (ridge)':'baseline:frequency_only|ridge',
        'Conservation only (ridge)':'baseline:conservation_only|ridge'}
for c in cells(20):
    k=BUFROW.get(c[0])
    if not k: continue
    v=buf['models'][k]
    chk('T20 %s unbuffered'%k,num(c[1]),v['unbuffered_ap'],0.0006)
    chk('T20 %s buffered'%k,num(c[2]),v['buffered_ap'],0.0006)
    chk('T20 %s change'%k,num(c[3]),v['delta_ap'],0.0011)
    # The control is what makes the change attributable to the buffer at all.
    chk('T20 %s control agrees'%k,v['control_agrees'],True)
    chk('T20 %s all rows scored'%k,v['buffered_n_scored'],buf['n'])
chk('T20 buffer width',buf['buffer_residues'],50)

# ---- T21 engineered-only labels
PROVROW={'Structure only (forest)':'baseline:structure_only|forest',
         'Structure only (ridge)':'baseline:structure_only|ridge',
         'Full model with ESM-2 (ridge)':'staged:stage5_plus_esm|ridge',
         'ESM-2 only (ridge)':'baseline:esm_only|ridge',
         'Frequency only (ridge)':'baseline:frequency_only|ridge',
         'Conservation only (ridge)':'baseline:conservation_only|ridge'}
PB=tp['sensitivity']['schemes']['position_blocks']
for c in cells(21):
    k=PROVROW.get(c[0])
    if not k: continue
    a=PB['committed_labels'][k]['average_precision']
    b=PB['engineered_only_labels'][k]['average_precision']
    chk('T21 %s committed'%k,num(c[1]),a,0.0006)
    chk('T21 %s engineered'%k,num(c[2]),b,0.0006)
    chk('T21 %s change'%k,num(c[3]),b-a,0.0011)
chk('T21 labels of weaker provenance',tp['n_value_from_weaker_record'],17)
chk('T21 class flips',tp['n_class_flips_engineered_only'],1)
chk('T21 every label has an engineered record',
    tp['every_label_has_an_engineered_record'],True)
chk('T21 no row dropped',tp['sensitivity']['n'],tp['n_tier_A'])

# ---- T22 artefacts exist
for c in cells(22):
    p=c[1].strip('`')
    chk('T22 exists %s'%p,os.path.exists(p),True)

# ---- prose figures quoted outside any table, parsed from the document
PAPERRAW=open(PAPER,encoding='utf-8').read()
# One logical line, so a rewrapped paragraph cannot move a line break into the
# middle of a match and switch a check off without anything failing.
PAPERTEXT=re.sub(r'\s+',' ',PAPERRAW)
_gb=met['breakdowns']['gene']; _dc=met['breakdowns']['drug_class']
_m=re.search(r'kinase \((\d\.\d+)\) and absent for helicase \((\d\.\d+)\)'
             r' and primase \((\d\.\d+)\)',PAPERTEXT)
chk('abstract quotes the per-gene APs',bool(_m),True)
if _m:
    chk('abstract HSV1:UL23 AP',float(_m.group(1)),_gb['HSV1:UL23']['best_model_ap'],0.0006)
    chk('abstract HSV1:UL5 AP',float(_m.group(2)),_gb['HSV1:UL5']['best_model_ap'],0.0006)
    chk('abstract HSV1:UL52 AP',float(_m.group(3)),_gb['HSV1:UL52']['best_model_ap'],0.0006)
# Each class is quoted against its own floor, since three of the four
# floors are far above the fourth and the sentence reads as a comparison.
_m=re.search(r'nucleoside analogues (\d\.\d+) against (\d\.\d+),'
             r' nucleotide analogue (\d\.\d+) against (\d\.\d+),'
             r' pyrophosphate analogue (\d\.\d+) against (\d\.\d+)',
             PAPERTEXT)
chk('3.6.1 quotes the drug-class APs',bool(_m),True)
if _m:
    for _i,_k in ((1,'nucleoside_analogue'),(3,'nucleotide_analogue'),
                  (5,'pyrophosphate_analogue')):
        chk('3.6.1 %s AP'%_k,float(_m.group(_i)),_dc[_k]['best_model_ap'],0.0006)
        chk('3.6.1 %s floor'%_k,float(_m.group(_i+1)),_dc[_k]['prevalence'],0.0006)
_m=re.search(r'helicase\u2013primase inhibitors (\d\.\d+) against a (\d\.\d+) floor',PAPERTEXT)
chk('3.6.1 quotes the HPI class figures',bool(_m),True)
if _m:
    chk('3.6.1 HPI class AP',float(_m.group(1)),
        _dc['helicase_primase_inhibitor']['best_model_ap'],0.0006)
    chk('3.6.1 HPI class floor',float(_m.group(2)),
        _dc['helicase_primase_inhibitor']['prevalence'],0.0006)

# ---- claims about *why* a result holds, which no value check can reach
_abs=PAPERTEXT.split('## Abstract')[1].split('**Keywords:**')[0]

# 3.2: two of the three apparent circulating resistance alleles fail on
# per-submission contribution and the third fails on drug mechanism. The
# abstract asserted all three failed the first way.
_cra=[r for r in rec if r['flag']=='circulating_resistance_allele']
chk('three alleles carry the circulating flag',len(_cra),3)
_sound=[r['aa_change'] for r in _cra if r['study_dominated']=='0']
chk('exactly one of the three passes per-submission scrutiny',len(_sound),1)
chk('and it is R41H',_sound[0] if _sound else '',   'R41H')
chk('the other two are study dominated',
    sorted(r['aa_change'] for r in _cra if r['study_dominated']=='1'),
    ['R176Q','R222C'])
chk('the abstract does not blame all three on per-submission contribution',
    'none survived scrutiny of per-submission' in _abs,False)

# 3.2 turns on the 2.3x being a foscarnet reading, not an aciclovir one. If a
# future catalogue refresh put 2.3 on aciclovir for R41H, the argument would
# collapse and nothing else here would notice.
_r41h=[r for r in R('data/raw/herpesdrg-db.tsv')
       if r['status'].strip()=='A' and r['virus'].upper().replace('-','')=='HSV1'
       and r['gene']=='UL23' and r['aa_change']=='R41H']
chk('R41H has catalogue records',len(_r41h)>0,True)
chk("R41H's 2.3 is the foscarnet value",
    sorted({r['Foscarnet'].strip() for r in _r41h if r['Foscarnet'].strip()
            and r['Foscarnet'].strip()[0].isdigit()}),['2.3'])
chk('no aciclovir record for R41H reaches the two-fold threshold',
    [v for v in (r['Aciclovir'].strip() for r in _r41h)
     if v and v[0].isdigit() and float(v)>=2.0],[])

# 3.6.2: 0.15 is the best-ranking model's coefficient; 0.31 is the highest any
# model reaches. The abstract gave the first as if it were the second.
_mods=met['models']
_byap=max(_mods.values(),key=lambda v:v['average_precision'])
_mccs=[v['mcc_at_2x'] for v in _mods.values() if v['mcc_at_2x'] is not None]
_m=re.search(r'best-ranking model reached a Matthews correlation of just '
             r'(\d\.\d+) at the pre-declared two-fold threshold, and no '
             r'model exceeded (\d\.\d+)',_abs)
chk('the abstract attributes the MCC to the best-ranking model',bool(_m),True)
if _m:
    chk('abstract MCC is that of the highest-AP model',
        float(_m.group(1)),_byap['mcc_at_2x'],0.006)
    chk('abstract names the highest MCC reached',
        float(_m.group(2)),max(_mccs),0.006)

# 3.4: the pN/pS contrast is HSV-1 only. The HSV-2 contrast was skipped, and
# HSV-2 UL30 runs higher than HSV-1 UL23, so the unscoped reading is false.
chk('the abstract scopes the pN/pS contrast to HSV-1',
    bool(re.search(r'In HSV-1, thymidine kinase was under substantially'
                   r' weaker',_abs)),True)
_sel={(r['virus'],r['gene']):r for r in R(
    'data/processed/selection_by_gene.tsv')}
chk('HSV-2 UL23 is unreliable, so the contrast could not be run there',
    _sel[('HSV2','UL23')]['reliable'],'0')
chk('HSV-2 UL30 runs higher than HSV-1 UL23',
    float(_sel[('HSV2','UL30')]['pN_pS'])>float(_sel[('HSV1','UL23')]['pN_pS']),
    True)

# 3.1: the flag is bounded at both ends (p2_01_reclassification.py:85 admits
# only the common and uncommon polymorphism bands), so the prose must be too.
# "common" is >10% here, and "above 1%" alone describes 49 entries, not 41.
chk('the abstract bounds the 41 at both ends',
    '41 lie between 1% and 50% yet carry no measured fold change in the '
    'catalogue' in _abs,True)
_nofc=[r for r in rec if r['observed']=='1' and not r['max_fold_change'].strip()
       and float(r['frequency'])>0.01]
chk('entries above 1% with no numeric fold change',len(_nofc),49)
_41=[r for r in rec if r['flag']=='unphenotyped_but_common']
chk('of those, the ones at or below 50% are the 41',
    sum(1 for r in _nofc if float(r['frequency'])<=0.50),41)
_key=lambda r:(r['virus'],r['gene'],r['aa_change'])
chk('and that set is exactly the flagged one',
    sorted(_key(r) for r in _nofc if float(r['frequency'])<=0.50),
    sorted(_key(r) for r in _41))
chk('the other eight are majority alleles, flagged reference_artifact',
    sorted({r['flag'] for r in _nofc if float(r['frequency'])>0.50}),
    ['reference_artifact'])
chk('all 41 exceed 1%',
    all(float(r['frequency'])>0.01 for r in _41) and len(_41)==41,True)
chk('but only 13 of them exceed the 10% common threshold',
    sum(1 for r in _41 if float(r['frequency'])>0.10),13)
# The upper bound is load-bearing for the reclassification flag too: these two
# satisfy "above 1% with a fold change at or below 2x" and are not candidates.
_loose=[r for r in rec if r['observed']=='1' and float(r['frequency'])>0.01
        and r['max_fold_change'].strip()
        and float(r['max_fold_change'])<=2.0
        and r['flag']!='reclassify_as_polymorphism']
chk('the 50% bound excludes two majority alleles from reclassification',
    sorted(r['aa_change'] for r in _loose),['K36E','N23S'])
chk('and both are above 50%',
    all(float(r['frequency'])>0.50 for r in _loose),True)

# 3.6.2: the 0.31 ceiling holds on the primary set. The secondary all-tiers set
# reaches 0.4377, which is why the abstract has to say which set it means.
chk('the abstract scopes the MCC ceiling to the primary set',
    'no model exceeded 0.31 on the 119 variants that carry engineered evidence'
    in _abs,True)
_sec=J('reports/phase4/metrics_summary.json')['label_sets'][
    'secondary_all_tiers']['schemes']
_secmcc=max(v['mcc_at_2x'] for sv in _sec.values()
            for v in sv['models'].values() if v['mcc_at_2x'] is not None)
chk('the secondary set exceeds that ceiling, so the scope is needed',
    _secmcc>0.31,True)
chk('the secondary ceiling is 0.4377',round(_secmcc,4),0.4377,0.00006)

# ---- the Introduction's claims about what the catalogue is
_intro=PAPERTEXT.split('## 1. Introduction')[1].split('## 2. ')[0]

# 1.1: an entry is not necessarily a patient isolate. evidence_tier records the
# strongest evidence available, so the engineered and lab-selected tiers are
# entries that no clinical isolate supports.
_tiers={}
for r in rec: _tiers[r['evidence_tier']]=_tiers.get(r['evidence_tier'],0)+1
chk('entries whose strongest evidence is a clinical isolate',
    _tiers.get('C_clinical_isolate'),445)
chk('entries with no clinical isolate behind them',
    _tiers.get('A_engineered',0)+_tiers.get('B_lab_selected',0),199)
chk('the introduction splits the catalogue by route, not by patient isolate',
    '445 have a clinical isolate as their strongest evidence and 199 do not'
    in _intro,True)
chk('and it no longer defines an entry as a patient isolate',
    'An entry means that someone sequenced an isolate from a patient' in _intro,
    False)
# Section 5 says no retrieved record carries treatment history, so the
# comparison population cannot be asserted to be treatment-naive.
chk('the introduction does not claim the comparison virus was never selected',
    'never selected for by treatment failure' in _intro,False)

# 1.2: the catalogue mostly labels the eleven majority alleles correctly. The
# risk is presence being read as a resistance call, not the catalogue asserting
# resistance. Counted over the frozen catalogue's own values.
_raw=[r for r in R('data/raw/herpesdrg-db.tsv') if r['status'].strip()=='A']
_DRUGS=[c for c in _raw[0] if c in ('Ganciclovir','Aciclovir','Cidofovir',
        'Foscarnet','Brincidofovir','Letermovir','Brivudine','Penciclovir',
        'Tomeglovir','Maribavir','Cyclopropavir','Amenamevir','Pritelivir')]
_nk=lambda v:v.upper().replace('-','')
_idx={}
for r in _raw:
    _idx.setdefault((_nk(r['virus']),r['gene'].strip(),r['aa_change'].strip()),
                    []).append(r)
_maj=[r for r in rec if r['frequency_band']=='majority_allele']
chk('majority alleles among the catalogued substitutions',len(_maj),11)
def _over2(rows):
    out=[]
    for q in rows:
        for d in _DRUGS:
            v=q.get(d,'').strip()
            if v and (v[0].isdigit() or v[0]=='.') and float(v)>2.0:
                out.append((d,v))
    return out
_hot=[(r['virus'],r['gene'],r['aa_change'],_over2(
        _idx.get((_nk(r['virus']),r['gene'],r['aa_change']),[])))
      for r in _maj]
_hot=[h for h in _hot if h[3]]
chk('only one majority allele carries a value above two-fold',len(_hot),1)
chk('and it is HSV-2 UL23 G39E',
    list(_hot[0][:3]) if _hot else [],['HSV2','UL23','G39E'])
chk('its above-threshold value is 2.4 against penciclovir',
    sorted(_hot[0][3]) if _hot else [],[('Penciclovir','2.4')])
chk('so ten of the eleven carry no value above two-fold',len(_maj)-len(_hot),10)
chk('the introduction says the catalogue mostly labels them correctly',
    'ten of the eleven carry only polymorphism calls or a fold change of one'
    in _intro,True)

# 1.3: Section 2.2 says de-duplication yields retained accessions, not
# demonstrably independent isolates. The introduction claimed the latter.
chk('2.2 declines to call the retained set independent isolates',
    'retained accessions rather than demonstrably independent isolates'
    in PAPERTEXT,True)
chk('and the introduction no longer contradicts it',
    'de-duplicating them to independent isolates' in _intro,False)

# 1.5: thymidine kinase does not dominate the catalogue by count -- polymerase
# carries more substitutions, and more of them above two-fold. What UL23
# dominates is density per residue.
_g={}
for r in rec: _g[r['gene']]=_g.get(r['gene'],0)+1
chk('UL23 catalogued substitutions',_g.get('UL23'),265)
chk('UL30 catalogued substitutions',_g.get('UL30'),353)
chk('so polymerase carries more entries than thymidine kinase',
    _g['UL30']>_g['UL23'],True)
_fc2={}
for r in rec:
    v=r['max_fold_change'].strip()
    if v and float(v)>2.0: _fc2[r['gene']]=_fc2.get(r['gene'],0)+1
chk('UL23 substitutions above two-fold',_fc2.get('UL23'),70)
chk('UL30 substitutions above two-fold',_fc2.get('UL30'),74)
chk('and polymerase leads on that count too',_fc2['UL30']>_fc2['UL23'],True)
_aa={}
for _v in ('HSV1','HSV2'):
    _nm=None
    for _ln in open('data/raw/reference/%s_cds_aa.fasta'%_v,
                       encoding='utf-8'):
        if _ln.startswith('>'):
            _nm=_ln; _g2=re.search(r'\[gene=([^\]]+)\]',_ln)
            _nm=_g2.group(1) if _g2 else None
            if _nm: _aa[(_v,_nm)]=''
        elif _nm: _aa[(_v,_nm)]+=_ln.strip()
chk('HSV-1 thymidine kinase length',len(_aa[('HSV1','UL23')].rstrip('*')),376)
chk('HSV-1 DNA polymerase length',len(_aa[('HSV1','UL30')].rstrip('*')),1235)
# HSV-2 polymerase is five residues longer, which is why the density claim has
# to stay within one virus rather than pool the counts.
chk('HSV-2 thymidine kinase length',len(_aa[('HSV2','UL23')].rstrip('*')),376)
chk('HSV-2 DNA polymerase length',len(_aa[('HSV2','UL30')].rstrip('*')),1240)
_gv={}
for r in rec: _gv[(r['virus'],r['gene'])]=_gv.get((r['virus'],r['gene']),0)+1
chk('HSV-1 UL23 catalogued substitutions',_gv.get(('HSV1','UL23')),225)
chk('HSV-1 UL30 catalogued substitutions',_gv.get(('HSV1','UL30')),277)
chk('the two-virus totals are the sum, so they need the other length too',
    [_gv[('HSV1','UL23')]+_gv[('HSV2','UL23')],
     _gv[('HSV1','UL30')]+_gv[('HSV2','UL30')]],[265,353])
chk('the introduction keeps the density within one virus',
    '225 across the 376 residues of HSV-1 thymidine kinase, against 277 across'
    ' the 1,235 of HSV-1 polymerase' in _intro,True)
chk('and does not pair a pooled count with one virus length',
    '265 across its 376 residues' in _intro,False)

# 1.1: the clinical route covers polymorphism surveys, not only treatment
# failure. Only 70 of the 445 carry any resistance signal at all.
_csig=0
for r in rec:
    if r['evidence_tier']!='C_clinical_isolate': continue
    if _over2(_idx.get((_nk(r['virus']),r['gene'],r['aa_change']),[])):
        _csig+=1; continue
    for q in _idx.get((_nk(r['virus']),r['gene'],r['aa_change']),[]):
        if any('resist' in q.get(d,'').lower() for d in _DRUGS):
            _csig+=1; break
chk('clinical-isolate entries carrying any resistance signal',_csig,70)
chk('so most of the 445 are polymorphism calls or at or below two-fold',
    _tiers['C_clinical_isolate']-_csig,375)
chk('the introduction gives the 70 and does not say treatment failure only',
    'only 70 carry any value above the two-fold threshold or any qualitative'
    ' resistance call' in _intro,True)
chk('and the clinical route names polymorphism surveys',
    'whether that isolate came from a treatment failure or from a polymorphism'
    ' survey' in _intro,True)

# 1.3: two of the three de-duplication levels read submission metadata, not
# sequence identity, so "as far as sequence identity allows" understated it.
_ex=J('reports/phase1/extract_summary.json')['removed_by']
chk('removed as identical sequences',_ex.get('identical'),281)
chk('removed on an identical strain name',_ex.get('serial_same_strain'),5)
chk('removed as the same patient, inferred from strain names',
    _ex.get('same_patient_serial'),18)
chk('so 23 removals rest on metadata rather than sequence',
    _ex['serial_same_strain']+_ex['same_patient_serial'],23)
chk('the introduction credits metadata as well as sequence identity',
    'de-duplicating them as far as sequence identity and submission metadata'
    ' allow' in _intro,True)

# ---- 2.2's filter order and partition
_s22=PAPERTEXT.split('### 2.2 ')[1].split('### 2.3 ')[0]
# The pipeline checks lab strain and host before de-duplication. Read off the
# source rather than asserted, so a reordering of deduplicate() fails here.
_dedup=open('scripts/p1_03_extract.py',encoding='utf-8').read()
_dedup=_dedup.split('def deduplicate(')[1].split('def main(')[0]
_order=[]
for _tag in ('lab_strain','non_human_host','identical','serial_same_strain',
             'same_patient_serial'):
    _order.append((_dedup.index('reasons["%s"]'%_tag),_tag))
chk('deduplicate() checks the strain and host filters first',
    [t for _,t in sorted(_order)],
    ['lab_strain','non_human_host','identical','serial_same_strain',
     'same_patient_serial'])
chk('2.2 says so rather than the reverse',
    'applies the laboratory-strain and host filters **before** de-duplication'
    in _s22,True)
chk('2.2 no longer claims de-duplication runs first',
    'before the laboratory-strain and host filters are applied' in _s22,False)

# The 544 partition has to close. 169 + 31 + 27 + 13 + 281 + 5 + 18.
_qc=R('data/interim/cds_qc.tsv')
_hascds={r['accession'] for r in _qc}
_anypass={r['accession'] for r in _qc if r['passed']=='1'}
_allfail=_hascds-_anypass
chk('accessions with no extracted CDS',1143-len(_hascds),169)
chk('accessions whose every extracted gene failed',len(_allfail),31)
chk('accessions with a passing gene',len(_anypass),943)
chk('the 544 partition closes',
    (1143-len(_hascds))+len(_allfail)+_ex['lab_strain']+_ex['non_human_host']
    +_ex['identical']+_ex['serial_same_strain']+_ex['same_patient_serial'],
    1143-599)
chk('2.2 states the whole partition, not three of its seven terms',
    'decompose as 169 with no target-gene annotation, 31 whose every extracted'
    ' gene failed quality control, and those 27, 13, 281, 5 and 18' in _s22,
    True)
chk('2.2 no longer offers 281, 5 and 18 as the partition of 544',
    'removing 281, 5 and 18 records **at their own stage**' in _s22,False)

# The CDS QC bucket must hold only accessions with no passing gene; the four
# records where Table 1 and the pipeline tally disagree are named in the prose.
_cdsqc=[r for r in acc if r['fate']=='excluded_cds_qc']
chk('no accession with a passing gene sits in the CDS QC fate',
    [r['accession'] for r in _cdsqc if r['accession'] in _anypass],[])
chk('the duplicate fate is exactly the sequence and strain removals',
    sum(1 for r in acc if r['fate']=='excluded_downstream_filter'),
    _ex['identical']+_ex['serial_same_strain'])
chk('and Table 1 differs from the tally in four records',
    len(_allfail)-len(_cdsqc)+(169-sum(1 for r in acc
        if r['fate']=='excluded_no_cds_extracted')),4)
chk('2.2 accounts for those four',
    'differs from that tally in exactly four records' in _s22,True)

# 2.1: the re-query timestamp is 2026-12-04 in UTC, like every other stamp in
# the section, and 33 days after the freeze.
_rq=J('reports/phase4/requery_check.json')['checked_at']
chk('the re-query ran on 2026-12-04 UTC',_rq[:10],'2026-12-04')
chk('2.1 gives the UTC date and the right interval',
    'unchanged on 2026-12-04, thirty-three days after the freeze' in PAPERTEXT,
    True)

# 2.2: 239-300 and 160-253 are sequence counts. Per-position coverage dips to
# 143, which 2.4's 5/143 relies on.
_pc=R('data/processed/position_coverage.tsv')
_cov1=[int(r['coverage']) for r in _pc if r['virus']=='HSV1']
_cov2=[int(r['coverage']) for r in _pc if r['virus']=='HSV2']
chk('HSV-1 per-position coverage range',[min(_cov1),max(_cov1)],[239,300])
chk('HSV-2 per-position coverage range',[min(_cov2),max(_cov2)],[143,253])
chk('2.2 separates sequence counts from per-position coverage',
    'per-position coverage runs lower, 239\u2013300 and 143\u2013253' in _s22,
    True)

# 2.2: two of those four isolation sources are throat swabs, not oral or
# cutaneous lesions.
_meta=R('data/interim/isolate_metadata.tsv')
_an={r['accession'] for r in acc if r['fate']=='analysed'}
_src=[r['isolation_source'].strip() for r in _meta
      if r['accession'] in _an and r['isolation_source'].strip()]
chk('populated isolation sources among the analysed',len(_src),56)
chk('two of them are throat',sum(1 for v in _src if v.lower()=='throat'),2)
chk('2.2 does not call a throat swab a cutaneous lesion',
    '4 oral or cutaneous lesion' in _s22,False)

# ---- 2.3 and Table 8: the primary-reference trace
_s23=PAPERTEXT.split('### 2.3 ')[1].split('### 2.4 ')[0]
_pr=J('reports/phase4/primary_refs.json')
_prt=R('data/release/primary_reference_table.tsv')
_rawall={r['mutation_id']:r for r in R('data/raw/herpesdrg-db.tsv')}

# The filter is read out of the source, so dropping it again fails here rather
# than silently restoring withdrawn records as primary references.
_src=open('scripts/p4_10_primary_refs.py',encoding='utf-8').read()
chk('p4_10 filters the catalogue to active records',
    'if r["status"].strip() == "A"' in _src,True)
chk('and no row of the released trace comes from an inactive record',
    sorted({_rawall[r['mutation_id']]['status'].strip() for r in _prt
            if r['mutation_id'] in _rawall}),['A'])

chk('entries in the primary-reference trace',_pr['n_entries'],48)
chk('records behind them',_pr['n_records'],146)
chk('distinct primary studies',_pr['n_unique_primary_dois'],20)
chk('polymorphism calls across the 48',
    _pr['qualitative_call_counts']['Polymorphism'],126)
chk('resistant calls across the 48',
    _pr['qualitative_call_counts']['Resistant'],5)
# Table 8's claim. Two entries carried a resistant call only through withdrawn
# records, and the paper named them as exceptions for two commits.
chk('no unphenotyped entry carries a resistant call',
    _pr['unphenotyped_entries_with_resistant_call'],[])
chk('all five resistant calls fall on reclassification candidates',
    sorted(_pr['reclassify_entries_with_resistant_call']),
    ['HSV1:UL23:V348I','HSV1:UL30:D672N'])
# Scoped to Table 8: Table 7's two reclassification candidates do carry a
# resistant call, and those records are active.
_t8=PAPERTEXT.split('Table 8: ')[1].split('**There are no exceptions')[0]
chk('no Table 8 row reports a resistant call',
    'resistant call in [' in _t8,False)
chk('every Table 8 qualitative record is a polymorphism',
    sorted({c[3].strip() for c in cells(8)}),['polymorphism'])
chk('and says so where the exceptions used to be',
    'all 41 of these substitutions carry only polymorphism calls' in PAPERTEXT,
    True)
_s32=_pr['section_3_2_alleles']
chk("Table 9's records",_s32['n_records'],22)
chk("Table 9's studies",_s32['n_unique_primary_dois'],9)
chk("Table 9's additional studies",
    len(_s32['dois_not_in_the_section_3_1_set']),8)
chk('2.3 quotes the active study count',
    'giving **20 distinct primary studies**' in _s23,True)
chk('2.3 quotes the active call counts',
    'there are 126 polymorphism calls and 5 resistant calls' in _s23,True)
chk("2.3 quotes Table 9's active counts",
    'with their 22 records and 9 studies' in _s23,True)

# The free-full-text count is an unrecorded manual determination; the gate
# can only hold the arithmetic consistent, which is what went wrong.
chk('2.3 counts the read and unread studies to 20',
    'Three of the 20 carry free full text; the remaining 17 are behind'
    ' subscriptions' in _s23,True)
# Scoped: the other '21' in the paper is the MSA sensitivity analysis's
# moved-variant count, which is unrelated.
chk('5 counts them to 20 as well',
    'all 20 studies were confirmed against Crossref and PubMed'
    in PAPERTEXT and 'Only 3 of the 20 have free full text' in PAPERTEXT,
    True)
chk('and 2.3 does not still say 21',
    '21' in _s23,False)

# Table 8's citation numbers, resolved through the reference list to DOIs and
# compared with primary_refs.json. The totals alone did not catch two rows
# still citing a study that only a withdrawn record supplied.
_reflist={}
for _ln in PAPERRAW.split('## References')[1].splitlines():
    _m=re.match(r'^(\d+)\. ',_ln.strip())
    if not _m: continue
    _d=re.search(r'doi:(\S+)',_ln)
    if _d: _reflist[int(_m.group(1))]=_d.group(1).rstrip('.')
chk('reference entries carrying a parsable DOI',len(_reflist),51)
_e=_pr['entries']
_bad=[]
for c in cells(8):
    _name=c[0].replace('**','').strip()
    _v,_g,_a=_name.split()
    _key='HSV%s:%s:%s'%(_v.split('-')[1],_g,_a)
    _want=sorted(_e[_key]['primary_dois'])
    _got=sorted(_reflist[int(n)] for n in re.findall(r'\[(\d+)\]',c[2]))
    if _want!=_got: _bad.append((_name,_got,_want))
chk('every Table 8 row cites exactly its active primary studies',_bad,[])
chk('and Table 8 has 41 rows',len(cells(8)),41)

# The two studies the prose singles out, counted over the flagged entries
# rather than quoted.
_per={}
for _k,_v in _e.items():
    if _v['flag']!='unphenotyped_but_common': continue
    for _d in _v['primary_dois']: _per[_d]=_per.get(_d,0)+1
_top=sorted(_per.items(),key=lambda kv:(-kv[1],kv[0]))[:2]
chk('the two studies supplying most of the 41',[n for _,n in _top],[18,15])
chk('3.1 quotes those two counts',
    'one supplies records for 18 of the 41 and the other for 15' in PAPERTEXT,
    True)
chk('and no longer exempts two of the 41',
    'in 39 of the 41 every call is a polymorphism call' in PAPERTEXT,False)
chk('3.1 says all 41 instead',
    'and in all 41 every call is a polymorphism call' in PAPERTEXT,True)
chk('3.1 counts the readable studies as three',
    'which is among the three whose full text could be read' in PAPERTEXT,True)

# Table 22 quotes the released trace's row count, which moved with the filter.
_prtn=len(_prt)
chk('released primary-reference trace rows',_prtn,168)
chk('and it is the Section 3.1 and Table 9 records together',
    _pr['n_records']+_pr['section_3_2_alleles']['n_records'],_prtn)
chk('Table 22 quotes that row count',
    'resistance alleles \u2014 %d rows, with drug,'%_prtn in PAPERTEXT,True)

# 2.3's claim about what 3.2 cites, counted rather than asserted.
_s32dois=set(_pr['section_3_2_alleles']['dois_not_in_the_section_3_1_set'])
_cited32={_reflist[int(n)] for n in
          re.findall(r'\[(\d+)\]',PAPERTEXT.split('### 3.2 ')[1]
                     .split('### 3.3 ')[0]) if int(n) in _reflist}
chk('additional studies cited in 3.2',len(_s32dois&_cited32),6)
chk('2.3 says six of the eight rather than each',
    'Section 3.2 cites six of the eight directly' in _s23,True)

# 2.4 points at Section 5 for the reproducibility caveat, so Section 5 has to
# carry it.
_s5=PAPERTEXT.split('## 5. Limitations')[1].split('## 6. ')[0]
chk('Section 5 records the alignment that does not reproduce',
    'whose multiple alignment does not reproduce between calls' in _s5,True)

# ---------------------------------------------------------------------------
# 2.5-2.8: the method prose, read out of the scripts that implement it.
_s25=PAPERTEXT.split('### 2.5 ')[1].split('### 2.6 ')[0]
_s26=PAPERTEXT.split('### 2.6 ')[1].split('### 2.7 ')[0]
_s27=PAPERTEXT.split('### 2.7 ')[1].split('### 2.8 ')[0]
_s28=PAPERTEXT.split('### 2.8 ')[1].split('## 3. ')[0]

# 2.5: study_dominated is a strict inequality, so "at least halves" overstated
# the test by one boundary case.
_recl=open('scripts/p2_01_reclassification.py',encoding='utf-8').read()
_recl=re.sub(r'\s+',' ',_recl)
chk('study_dominated is a strict inequality in the code',
    'loso_min < 0.5 * freq' in _recl,True)
chk('2.5 says more than halves',
    'dropping a single study more than halves the' in _s25,True)
chk('and no longer says at least halves',
    'at least halves' in _s25,False)

# 2.5: the ascertainment columns are filled for the catalogued entries only.
_mast=R('data/release/master_variant_table.tsv')
_obs=[r for r in _mast if r['observed']=='1']
_filled=[r for r in _obs if r['n_studies_carrying'].strip()]
chk('observed rows in the master table',len(_obs),747)
chk('of which carry ascertainment diagnostics',len(_filled),128)
chk('and the rest are blank',len(_obs)-len(_filled),619)
chk('every filled row is a catalogued one',
    sorted({r['in_catalogue'] for r in _filled}),['1'])
chk('and they are the observed reclassification entries',
    sum(1 for r in rec if r['observed']=='1'),len(_filled))
chk('2.5 states the catalogued scope',
    'computed for the 128 observed catalogued substitutions and left blank'
    ' for the 619' in _s25,True)
chk('2.5 no longer claims every frequency carries them',
    'every frequency additionally carries' in _s25,False)

# 2.6: the selection script forbids reading its ratio as a between-species
# dN/dS, which the paper's own sentence had done.
_sel=open('scripts/p2_02_selection.py',encoding='utf-8').read()
chk('the selection script reports pN/pS',
    'must not be read as dN/dS' in _sel,True)
chk('2.6 names the statistic pN/pS',
    'the reported statistic is the ratio $p_N/p_S$' in _s26,True)
chk('and no longer calls it dN/dS',
    'the reported statistic is the ratio $d_N/d_S$' in _s26,False)
chk('the concentration numerator counts sequences, not fractional Nd',
    'site_nonsyn[ri + 1] += 1' in _sel,True)
chk('2.6 says so',
    'counted as the number of sequences differing non-synonymously at each'
    ' site' in _s26,True)

# 2.6/2.8: the selection bootstrap re-seeds inside the per-gene function.
_br=_sel.split('def bootstrap_ratio(')[1].split('def ')[0]
chk('bootstrap_ratio constructs its own generator',
    'random.Random(seed)' in _br,True)
chk('2.8 does not claim one seeding for both bootstraps',
    'seeded once per run.' in _s28,False)
chk('2.8 says the selection bootstrap re-seeds per gene',
    're-seeds from the same constant for each gene' in _s28,True)

# 2.7: six baselines but five stages, because blosum_only is a subset of
# properties_only rather than a group beside it.
_bl=open('scripts/p3_04_baselines.py',encoding='utf-8').read()
import ast as _ast
# The two definitions are executed on their own, in order, so the gate reads
# the sets the script builds rather than a copy of them. STAGES is written in
# terms of FEATURE_SETS, so literal_eval alone cannot see it.
_tree=_ast.parse(_bl)
_defs=[_n for _n in _tree.body
       if isinstance(_n,_ast.Assign) and isinstance(_n.targets[0],_ast.Name)
       and _n.targets[0].id in ('FEATURE_SETS','STAGES')]
chk('p3_04 defines the feature sets and the stages once each',
    [_n.targets[0].id for _n in _defs],['FEATURE_SETS','STAGES'])
_consts={}
exec(compile(_ast.Module(body=_defs,type_ignores=[]),'p3_04','exec'),_consts)
_FS=_consts['FEATURE_SETS']; _ST=_consts['STAGES']
chk('feature sets defined',len(_FS),6)
chk('staged models defined',len(_ST),5)
chk('blosum_only is a subset of properties_only',
    set(_FS['blosum_only'])<=set(_FS['properties_only']),True)
chk('no stage adds exchangeability on its own',
    [k for k in _ST if 'blosum' in k],[])
chk('the stages are cumulative',
    [set(_ST[k])>=set(_ST[j]) for k,j in zip(list(_ST)[1:],list(_ST))],
    [True]*4)
chk('2.7 counts five cumulative steps',
    'the staged models proceed in **five** cumulative steps' in _s27,True)
chk('2.7 no longer says the baselines are added in that order',
    'the staged models add them in that order' in _s27,False)
chk('both estimators impute with the training-fold median',
    _bl.count('SimpleImputer(strategy="median")'),2)
chk('only one standardises',_bl.count('StandardScaler()'),1)
chk('2.7 says so',
    'impute a missing feature with the median of the training fold' in _s27
    and 'the ridge pipeline also standardises' in _s27,True)

# 2.7: the variants the imputer exists for.
_nostruct=[r for r in mod if not r['struct_rsa'].strip()]
chk('model rows without structural coordinates',len(_nostruct),16)
chk('of which in the primary tier A set',
    sum(1 for r in _nostruct if r['tier']=='A'),6)
chk('2.7 quotes both counts',
    'the 6 variants of the primary 119 without structural coordinates'
    ' require, and the 16 of 235' in _s27,True)

# 2.7: structures come from a curated candidate list, with a coverage and
# ligand condition, and site_resolved has a threshold of its own.
_st=open('scripts/p3_02_structure.py',encoding='utf-8').read()
chk('candidates are a per-gene list tried in order',
    'CANDIDATES = {' in _st and 'for pdb_id in cands:' in _st,True)
chk('the best-covering chain wins',
    'r["coverage"] > chosen["coverage"]' in _st,True)
chk('the search stops on coverage and a ligand',
    'chosen["coverage"] > 0.85 and chosen["n_ligand_atoms"]' in _st,True)
chk('a resolved site is five contacts',
    'int(contacts >= 5)' in _st,True)
chk('2.7 describes the candidate list',
    'tried in order, keeping the best-covering chain and stopping once one'
    ' exceeds 85% coverage with at least one ligand atom' in _s27,True)
chk('2.7 gives the resolved-site threshold',
    'resolved at five or more residues within 5' in _s27,True)
chk('2.7 no longer says selection was by coverage alone',
    'selected automatically by alignment coverage from the' in _s27,False)

# 2.7: ESM-2 scores long proteins in overlapping windows.
_esm=open('scripts/p3_01_esm.py',encoding='utf-8').read()
for _nm,_want in (('WINDOW',1000),('STRIDE',500)):
    chk('p3_01 %s'%_nm,
        int(_esm.split('%s = '%_nm)[1].split('\n')[0]),_want)
import glob as _glob
_long=[]
for _f in sorted(_glob.glob('data/raw/reference/*.faa')):
    _seq=''.join(l.strip() for l in open(_f,encoding='utf-8')
                 if not l.startswith('>'))
    if len(_seq)>1000: _long.append(os.path.basename(_f))
chk('reference proteins longer than one window',len(_long),4)
chk('2.7 no longer says one pass over the masked sequence',
    'run once over the masked sequence' in _s27,False)

# 2.8: the precision threshold is the end of a tied run.
_met=open('scripts/p4_01_metrics.py',encoding='utf-8').read()
_par=_met.split('def precision_at_recall(')[1].split('def ')[0]
chk('precision_at_recall reads recall at threshold ends',
    'threshold_ends(s[order])' in _par,True)
chk('2.8 describes a score threshold, not a rank',
    'precision at the highest score threshold' in _s28,True)
chk('and no longer a smallest rank k',
    'smallest rank $k$' in _s28,False)

# 2.8: which metrics carry an interval.
_bc=_met.split('def bootstrap_ci(')[1].split('def ')[0]
_keep=sorted(_k for _k in ('average_precision','precision_at_95_recall',
                           'mcc_at_2x','spearman','auroc_not_primary',
                           'calibration') if '"%s": []'%_k in _bc)
chk('bootstrap_ci covers four metrics',
    _keep,['average_precision','mcc_at_2x','precision_at_95_recall',
           'spearman'])
chk('AUROC and calibration are computed without one',
    'auroc_not_primary' in _met and '"calibration": calibration(' in _met,
    True)
chk('2.8 names the four',
    '2,000 replicates for average precision, precision at 95% recall, the'
    ' Matthews correlation and the Spearman coefficient' in _s28,True)
chk('2.8 says which are point estimates',
    'reported as point estimates without intervals' in _s28,True)
chk('2.8 no longer says every model metric',
    '2,000 replicates for every model metric' in _s28,False)

# 2.8: Holm runs inside the per-scheme loop, so the family is the scheme.
_mainsrc=_met.split('def main(')[1]
_i_scheme=_mainsrc.index('for scheme in schemes:')
_i_holm=_mainsrc.index('holm(pvals)')
chk('the Holm call sits after the scheme loop opens',_i_holm>_i_scheme,True)
_holmline=[l for l in _mainsrc.splitlines() if 'holm(pvals)' in l][0]
chk('and is indented inside it',
    len(_holmline)-len(_holmline.lstrip())>=12,True)
chk('2.8 scopes the correction to one scheme',
    'comparisons within each cross-validation scheme' in _s28,True)

# ---------------------------------------------------------------------------
# 3.1: the gene scope of the two captions, the rare band's boundary, and
# Table 7's citation column.
_s31=PAPERTEXT.split('### 3.1 ')[1].split('### 3.2 ')[0]
# Gate 1 had never opened the published figure data, so the figure captions
# were prose nothing compared against.
_fig=J('reports/phase4/figures/figure_data.json')
_figbands=_fig['figure1A_bands']
chk('the figure bands sum to the catalogue',sum(_figbands.values()),len(rec))
_FIGBAND={'Not assessed':'not_assessed','Not observed':'not_observed',
          'Singleton':'singleton','Rare (\u22641%)':'rare',
          'Uncommon (1-10%)':'uncommon_polymorphism',
          'Common (10-50%)':'common_polymorphism',
          'Majority (>50%)':'majority_allele'}
_bandn={}
for r in rec: _bandn[r['frequency_band']]=_bandn.get(r['frequency_band'],0)+1
chk('every figure band label is a known band',
    sorted(_figbands),sorted(_FIGBAND))
for _k,_v in sorted(_figbands.items()):
    chk('figure band %s'%_FIGBAND[_k],_v,_bandn[_FIGBAND[_k]])

# The catalogue is not confined to the four target genes: one entry is in UL29,
# which is why a band called "not assessed" exists at all.
_bygene={}
for r in rec: _bygene[r['gene']]=_bygene.get(r['gene'],0)+1
chk('catalogued substitutions in the four target genes',
    sum(v for g,v in _bygene.items() if g in ('UL23','UL30','UL5','UL52')),643)
chk('and in UL29',_bygene.get('UL29',0),1)
chk('Table 5 names the split',
    'Table 5: The population frequency bands for the 644 catalogued'
    ' substitutions \u2014 643 in UL23, UL30, UL5 and UL52 and one in UL29'
    in PAPERTEXT,True)
chk('the Figure 1 caption names it too',
    'all 644 catalogued substitutions \u2014 643 in UL23, UL30, UL5 and UL52'
    ' and one in UL29' in PAPERTEXT,True)
chk('neither still puts all 644 in the four genes',
    '644 catalogued substitutions in UL23' in PAPERTEXT,False)

# The band comparisons are strict, so "rare" reaches 1% and "uncommon" starts
# above it. Four entries sit exactly on that boundary.
_atpc=[r for r in rec if r['frequency'].strip()
       and abs(float(r['frequency'])-0.01)<1e-12]
chk('entries at exactly 1%',len(_atpc),4)
chk('and every one of them is banded rare',
    sorted({r['frequency_band'] for r in _atpc}),['rare'])
chk('no uncommon entry sits at or below 1%',
    [r['aa_change'] for r in rec if r['frequency_band']=='uncommon_polymorphism'
     and float(r['frequency'])<=0.01],[])
chk('Table 5 bounds the rare band at or below 1%',
    '| Rare (\u22641%) | 21 |' in PAPERTEXT,True)
chk('and no longer calls it below 1%','Rare (<1%)' in PAPERTEXT,False)
chk('the figure uses the same label',
    'Rare (\u22641%)' in _figbands,True)

# Table 7's citations, resolved through the reference list to DOIs and compared
# with primary_refs.json, the same way Table 8's are. Two rows had cited two of
# their three studies.
_bad7=[]
for c in cells(7):
    _name=c[0].replace('**','').strip()
    _v,_g,_a=_name.split()
    _key='HSV%s:%s:%s'%(_v.split('-')[1],_g,_a)
    _want=sorted(_e[_key]['primary_dois'])
    _got=sorted(_reflist[int(n)] for n in
                re.findall(r'\[(\d+)\]',c[4]+' '+c[5]))
    if _want!=_got: _bad7.append((_name,_got,_want))
chk('every Table 7 row cites exactly its active primary studies',_bad7,[])
chk('and Table 7 has seven rows',len(cells(7)),7)
chk('which is the reclassification flag count',
    sum(1 for r in rec if r['flag']=='reclassify_as_polymorphism'),
    len(cells(7)))

# 3.1 names the third study on D672N rather than describing it uncited.
_d672=sorted(_e['HSV1:UL30:D672N']['primary_dois'])
chk("D672N's primary studies",len(_d672),3)
chk('3.1 cites the third by number',
    'a third [42] lists D672N among natural polymorphisms' in _s31,True)
chk('and names the polymorphism record on V348I',
    'records V348I as a polymorphism [30]' in _s31,True)

# The figure's strip is two categories, and the caption says which.
chk('figure 1B rows without a frequency',_fig['figure1B']['n_without_frequency'],
    211)
chk('of which not observed',_fig['figure1B']['n_not_observed'],210)
chk('and not assessed',_fig['figure1B']['n_not_assessed'],1)
chk('the caption splits them',
    'The 211 with no frequency to plot \u2014 210 sought and not found, and'
    ' HSV-1 UL29 P597L, which no retained sequence covers' in PAPERTEXT,True)
chk('and no longer calls the whole strip not observed',
    'Substitutions never observed in circulating virus are placed in the'
    ' jittered strip' in PAPERTEXT,False)

# ---------------------------------------------------------------------------
# 3.2 and 3.6: the bracketed intervals, the drug-class caveat, and R222C
# before the patient-level collapse.
_s36=PAPERTEXT.split('### 3.6 ')[1].split('#### 3.6.1 ')[0]
_s361=PAPERTEXT.split('#### 3.6.1 ')[1].split('#### 3.6.2 ')[0]

# Table 12 quotes an interval beside two of its point estimates. The point
# estimates were checked; the brackets were not, and both drifted.
_mods=met['models']
for _lab,_key in (('Structure only (forest)','baseline:structure_only|forest'),
                  ('Structure only (ridge)','baseline:structure_only|ridge')):
    _row=[c for c in cells(12) if c[0].replace('**','').strip()==_lab]
    chk('T12 has a row for %s'%_lab,len(_row),1)
    if not _row: continue
    _m=re.search(r'\[([\d.]+), ([\d.]+)\]',_row[0][1])
    chk('T12 %s quotes an interval'%_lab,bool(_m),True)
    if _m:
        _ci=_mods[_key]['ci95']['average_precision']
        chk('T12 %s AP CI low'%_lab,float(_m.group(1)),round(_ci[0],3),0.0006)
        chk('T12 %s AP CI high'%_lab,float(_m.group(2)),round(_ci[1],3),0.0006)

# No other Table 12 row carries a bracket, so the two above are the whole of
# what this check has to cover.
chk('T12 rows carrying an interval',
    sum(1 for c in cells(12) if '[' in c[1]),2)

# 3.6: the table lists the single-group baselines only, and says so.
chk('T12 lists the eight baselines',len(cells(12)),8)
chk('and every row is a single-group baseline',
    [c[0] for c in cells(12) if 'full model' in c[0].lower()
     or 'stage' in c[0].lower()],[])
chk('the caption says which models it holds',
    'the eight single-group baselines' in PAPERTEXT,True)

# 3.6: the Holm count, which three companion documents had stale.
_cmp=[(k,v['vs_frequency_ap']) for k,v in _mods.items()
      if v.get('vs_frequency_ap')]
chk('model-versus-baseline comparisons',len(_cmp),21)
chk('models beating frequency after Holm',
    sum(1 for _,v in _cmp if v['significant_after_holm']),5)
chk('and clear uncorrected',sum(1 for _,v in _cmp if v['p_two_sided']<0.05),8)
chk('3.6 says five',
    '**five\nmodels beat frequency on average precision**'.replace('\n',' ')
    in PAPERTEXT,True)

# 3.6.1: the drug classes group by the drugs tested, not by the label, and the
# one variant that makes the difference visible is named.
_hpi=_dc['helicase_primase_inhibitor']
chk('the frequency baseline on the HPI subset',_hpi['frequency_ap'],0.5929,
    0.0006)
chk('which is above the structure model there',
    _hpi['frequency_ap']>_hpi['best_model_ap'],True)
chk('and 3.6.1 says so',
    'the frequency baseline reaches 0.593, marginally above the structure'
    ' model' in _s361,True)
_msrc={(r['virus'],r['gene'],r['aa_change']):r for r in mas}
_hpivars=[r for r in mod if r['tier']=='A'
          and any(d in (_msrc.get((r['virus'],r['gene'],r['aa_change']),{})
                        .get('drugs_tested','') or '')
                  for d in ('Amenamevir','Pritelivir'))]
chk('3.6.1 says what the classes group',
    'These classes group the variants by the drugs they were tested'
    ' against, not the labels.' in _s361,True)
chk('and that the label is the maximum over every drug',
    'while its label stays the maximum fold change over every drug'
    in _s361,True)
chk('variants in the HPI class',len(_hpivars),_hpi['n'])
chk('of which outside UL5 and UL52',
    sorted((r['gene'],r['aa_change']) for r in _hpivars
           if r['gene'] not in ('UL5','UL52')),[('UL23','R163H')])
_r163=[r for r in _rawall.values() if r['status'].strip()=='A'
       and _nk(r['virus'])=='HSV1' and r['gene'].strip()=='UL23'
       and r['aa_change'].strip()=='R163H']
_hpivals=sorted(v for r in _r163 for v in
                (r.get('Amenamevir','').strip(),r.get('Pritelivir','').strip())
                if v)
chk("R163H's helicase-primase readings",_hpivals,['1.6','1.7'])
chk('both below the two-fold threshold',
    all(float(v)<2.0 for v in _hpivals),True)
chk('3.6.1 names it and its values',
    'HSV-1 UL23 R163H, which enters as a positive on a 324-fold ganciclovir'
    ' value while the two helicase' in _s361
    and '1.7-fold for amenamevir and 1.6-fold for pritelivir' in _s361,True)

# 3.2: the pre-collapse frequency, recomputed rather than quoted from a
# superseded run. The patient level is switched off and the extractor rerun.
import importlib,sys
sys.path.insert(0,'scripts')
_ex=importlib.import_module('p1_03_extract')
_meta=_ex.parse_metadata()
_recs,_qc,_nt=_ex.extract()
def _r222(kept):
    u=[(a,g['UL23']) for (v,a),g in kept.items()
       if v=='HSV1' and 'UL23' in g]
    return len(u),sum(1 for _,aa in u if len(aa)>=222 and aa[221]=='C'),\
           {a for a,aa in u if len(aa)>=222 and aa[221]=='C'}
_kept_on,_=_ex.deduplicate(_recs,_meta)
_orig=_ex.patient_groups
_ex.patient_groups=lambda r,m: {}
try: _kept_off,_=_ex.deduplicate(_recs,_meta)
finally: _ex.patient_groups=_orig
_n_on,_c_on,_set_on=_r222(_kept_on)
_n_off,_c_off,_set_off=_r222(_kept_off)
chk('HSV-1 UL23 isolates analysed',_n_on,239)
chk('R222C carriers among them',_c_on,11)
chk('HSV-1 UL23 isolates without the patient collapse',_n_off,253)
chk('R222C carriers among those',_c_off,19)
chk('the pre-collapse frequency',round(_c_off/_n_off,3),0.075,0.0006)
chk('carriers the patient level discards',len(_set_off-_set_on),9)
chk('carriers that exist only when it runs',len(_set_on-_set_off),1)
chk('which nets to the eight the paper quotes',
    len(_set_off-_set_on)-len(_set_on-_set_off),_c_off-_c_on)
chk('3.2 quotes 7.5% rather than 7.6%',
    '19 carriers among 253 HSV-1 UL23 sequences, or 7.5%, against 11 among'
    ' 239, or 4.6%' in PAPERTEXT,True)
chk('and no longer says 7.6%','7.6%' in PAPERTEXT,False)
chk('3.2 separates the nine from the net eight',
    'Nine of the 19 are discarded by it' in PAPERTEXT
    and 'Nine lost against one gained is the eight.' in PAPERTEXT,True)

# 3.2: counting a unit as a carrier when any of its samples carries R222C.
_groups=_ex.patient_groups(_recs,_meta)
def _res(a):
    g=_recs.get(('HSV1',a))
    return g['UL23'][221] if g and 'UL23' in g and len(g['UL23'])>=222 else None
_anyc=0; _added=[]
for (v,a),g in _kept_on.items():
    if v!='HSV1' or 'UL23' not in g: continue
    _p=_groups.get((v,a))
    _sibs=[a] if _p is None else [x for (vv,x),pp in _groups.items()
                                  if vv==v and pp==_p]
    if any(_res(x)=='C' for x in _sibs):
        _anyc+=1
        if _res(a)!='C': _added.append('|'.join(map(str,_p)))
chk('units carrying R222C in any sample',_anyc,14)
# The three the reading adds are the three collapsed patients whose
# retained representative is wild-type, which is what 11 + 3 = 14 means.
chk('units the reading adds to the 11',sorted(_added),
    ['HSV1|25926637|10','HSV1|ACC:KX|20','HSV1|ACC:KX|914'])
chk('and they are exactly the gap',_anyc-_c_on,len(_added))
chk('which is a frequency of',round(_anyc/_n_on,3),0.059,0.0006)
chk('3.2 gives that reading too',
    'adds exactly those three to the 11, giving 14 of 239, or 5.9%'
    in PAPERTEXT,True)
_pc=R('data/interim/patient_collapse.tsv')
chk('accessions the patient level collapsed',len(_pc),18)
chk('of which carry R222C',
    sum(1 for r in _pc if _res(r['dropped_accession'])=='C'),10)
chk('3.2 counts three of the four collapsed patients, not two of three',
    'for three of the four collapsed patients it does not carry it' in
    PAPERTEXT,True)
chk('and it no longer says two of three',
    'two of these three patients it does not carry it' in PAPERTEXT,False)
chk('patient groups with an R222C discard whose kept sample is not one',
    sorted({r['patient_key'] for r in _pc
            if _res(r['dropped_accession'])=='C'
            and _res(r['kept_representative'])!='C'}),
    ['HSV1|25926637|10','HSV1|ACC:KX|20','HSV1|ACC:KX|914'])
chk('3.2 says the retained sample need not carry it',
    'the retained sample is the lowest accession of the group rather than the'
    ' one carrying the substitution' in PAPERTEXT,True)
chk('and no longer calls every discard a repeat of a counted carrier',
    'The carriers removed were repeat samples of patients already counted,'
    ' not independent carriers.' in PAPERTEXT,False)

# 3.6.2: the dispersion readings are of the ridge fits.
for _k,_want in (('baseline:conservation_only|ridge',0.17),
                 ('baseline:frequency_only|ridge',0.06),
                 ('baseline:conservation_only|forest',0.02),
                 ('baseline:frequency_only|forest',0.49)):
    chk('calibration slope %s'%_k,
         round(_mods[_k]['calibration']['slope'],2),_want,0.0006)
chk('3.6.2 names the estimator',
    'readings are of the ridge fits of those two feature sets; the forest fits'
    ' of the same two behave differently, at slopes of 0.02 and 0.49' in
    PAPERTEXT,True)
chk('and no longer attributes them to the feature set alone',
    "Conservation's slope is 0.17" in PAPERTEXT,False)

# 3.6.2: stage 4 is named the same way in both places it appears.
chk('the two degenerate Holm winners',
    sorted(k for k,v in _cmp if v['significant_after_holm']
           and _mods[k]['threshold_degenerate']),
    ['staged:stage4_plus_structure|forest','staged:stage5_plus_esm|forest'])
chk('3.6.2 names stage 4 as it is named in 3.6',
    'the full model without ESM-2 and the full model with ESM-2 added, both'
    ' under a random forest' in PAPERTEXT,True)
chk('and not as the full model with structure added',
    'the full model with structure added' in PAPERTEXT,False)

# Figure 3A plots five of the six gene groups, and the caption says why.
chk('gene groups with a defined average precision',
    sorted(k for k,v in _gb.items() if 'best_model_ap' in v),
    sorted(_fig['figure3A']))
chk('variants in the plotted groups',
    sum(v['n'] for k,v in _gb.items() if 'best_model_ap' in v),101)
chk('and the one left out is single-class',
    [k for k,v in _gb.items() if 'best_model_ap' not in v],['HSV2:UL30'])
chk('the Figure 3 caption says so',
    'HSV-2 UL30 is omitted: all 18 of its variants are positive' in PAPERTEXT,
    True)

# 3.2: R41H's other three readings are not all 1.0.
_brun=[r for r in _rawall.values() if r['status'].strip()=='A'
       and _nk(r['virus'])=='HSV1' and r['gene'].strip()=='UL23'
       and r['aa_change'].strip()=='R41H'
       and 'srep29903' in r.get('ref_doi','')]
chk('the recombinant record behind the 2.3-fold',len(_brun),1)
_vals=sorted(float(_brun[0][d]) for d in
             ('Aciclovir','Penciclovir','Brivudine') if _brun[0][d].strip())
chk("its three non-foscarnet readings",_vals,[1.0,1.0,1.1])
chk('so they are not all 1.0',len(set(_vals)),2)
chk('and the foscarnet one is the 2.3',float(_brun[0]['Foscarnet']),2.3)
chk('3.2 gives the range rather than a single value',
    'other three drugs sit between 1.0- and 1.1-fold' in PAPERTEXT,True)

# 2.3: P597L is flagged not_assessed, which is its own band and its own flag.
_p597=[r for r in rec if r['aa_change']=='P597L']
chk('P597L is flagged not_assessed',
    [r['flag'] for r in _p597],['not_assessed'])
chk('and it is the only such entry',
    sum(1 for r in rec if r['flag']=='not_assessed'),1)
chk('2.3 does not file it under not observed',
    'counted below under "not observed"' in _s23,False)

# 2.3: one of the eleven dropped tier A substitutions carries a polymorphism
# call rather than a resistance call.
_tier=R('data/processed/hsv_mutations_tiered.tsv')
_inmd={(r['virus'],r['gene'],r['aa_change']) for r in mod}
_dropA=[r for r in _tier if r['evidence_tier']=='A_engineered'
        and (r['virus'],r['gene'],r['aa_change']) not in _inmd]
chk('tier A substitutions dropped before modelling',len(_dropA),14)
_noFC=[r for r in _dropA if not r['max_fold_change'].strip()]
chk('of those, the ones with no numeric fold change',len(_noFC),11)
def _calls(r):
    out=set()
    for q in _idx.get((_nk(r['virus']),r['gene'],r['aa_change']),[]):
        for d in _DRUGS:
            v=q.get(d,'').strip()
            if v and not (v[0].isdigit() or v[0]=='.'): out.add(v)
    return out
chk('and exactly one of the eleven has no resistance call',
    sorted(r['aa_change'] for r in _noFC if 'Resistant' not in _calls(r)),
    ['D77N'])
chk('2.3 names it rather than counting it with the other ten',
    'ten a resistance call and one, HSV-1 UL23 D77N, a polymorphism call'
    in _s23,True)

# 2.3: A719V's duplicate is six records under two string forms, with a leading
# tab, not one stray character inside the field.
_a719=[r for r in R('data/raw/herpesdrg-db.tsv')
       if r['status'].strip()=='A' and r['gene'].strip()=='UL30'
       and _nk(r['virus'])=='HSV1' and r['aa_change'].strip()=='A719V']
chk('active A719V records',len(_a719),6)
chk('under two distinct unstripped forms',
    len({r['aa_change'] for r in _a719}),2)
chk('and the odd one carries a leading tab',
    sorted(r['aa_change'] for r in _a719 if r['aa_change']!='A719V'),
    ['\tA719V'])
chk('2.3 describes it as leading rather than inside the field',
    'with a leading tab' in _s23,True)

# 2.4: the alignment is not reproducible on HSV-2 UL23, so the claim that it is
# must not come back.
chk('2.4 does not claim run-to-run reproducibility',
    'so the alignment is reproducible run to run' in PAPERTEXT,False)
chk('2.4 names the set that does not reproduce',
    'while HSV-2 UL23' in PAPERTEXT and 'does not, returning 467 or 474'
    in PAPERTEXT,True)

# Captions and headings that described the data wrongly.
chk('2.2 is not titled for independent isolates',
    '### 2.2 Curation to independent isolates' in PAPERRAW,False)
chk("Table 5's caption does not call them independent",
    '599 independent isolates' in PAPERTEXT,False)
chk("Table 8's caption carries the upper bound",
    'Table 8: The 41 substitutions between 1% and 50% frequency' in PAPERTEXT,
    True)

# The reference list: entry 45 was cited only by the withdrawn record.
_refs=PAPERRAW.split('## References')[1]
_nums=[int(m) for m in re.findall(r'(?m)^(\d+)\. ',_refs)]
chk('reference entries',len(_nums),53)
chk('numbered 1 to 53 with no gaps',_nums,list(range(1,54)))
_cited={int(m) for m in re.findall(r'\[(\d+)\]',
        PAPERRAW.split('## References')[0]) if 1<=int(m)<=53}
chk('every entry is cited',sorted(set(_nums)-_cited),[])
chk('and every citation has an entry',sorted(_cited-set(_nums)),[])
chk('and no longer says thymidine kinase dominates the catalogues',
    'dominates resistance catalogues' in PAPERTEXT,False)

# 1.6: three of the four genes have a resolved site. Only UL52 does not, which
# is what 3.6.1 already said.
_st=J('reports/phase3/structure_summary.json')
chk('genes with a resolved active site',
    sorted(k for k,v in _st.items() if v['site_resolved']==1),
    ['HSV1:UL23','HSV1:UL30','HSV1:UL5','HSV2:UL23','HSV2:UL30','HSV2:UL5'])
chk('and the unresolved one is primase in both viruses',
    sorted(k for k,v in _st.items() if v['site_resolved']==0),
    ['HSV1:UL52','HSV2:UL52'])
chk('UL5 has ligand contacts, so resolution is not unique to UL23',
    _st['HSV1:UL5']['n_contacts']>0 and _st['HSV1:UL30']['n_contacts']>0,True)
chk('the introduction scopes the unresolved site to primase',
    'of which only primase lacks a resolved active site' in _intro,True)
chk('and no longer calls UL23 the one gene with a resolved site',
    'the one gene where a bound nucleoside resolves the active site'
    in _intro,False)
# The ranking is not confined to UL23 either: HSV-1 UL30 lifts +0.200 over its
# own floor, above the overall +0.185, so "concentrated" needed replacing.
chk('the introduction calls polymerase intermediate rather than signal-free',
    'intermediate in DNA polymerase' in _intro,True)
# 1vtk binds TMP and ADP -- nucleotides. The prose names them now.
chk('3.6.2 names the bound ligands',
    'thymidine monophosphate and ADP bound in `1vtk`' in PAPERTEXT,True)

# 4: the same defect was in the discussion. UL5 has a resolved site (40
# contacts) and still shows no skill, so the result does not follow resolution.
chk('4 does not tie the result to structural resolution alone',
    'the result holds in the genes where a bound ligand resolves the active'
    ' site and not in those where it does not' in PAPERTEXT,False)
chk('4 names helicase as resolved but skill-free',
    'helicase shows no skill despite having a resolved site' in PAPERTEXT,True)
# Derived from the same breakdown the T13 cells are checked against, so the
# claim moves with the metrics rather than with a literal in this file.
_u5=gb['HSV1:UL5']; _u52=gb['HSV1:UL52']
chk('helicase has a resolved site',_st['HSV1:UL5']['site_resolved'],1)
chk('and still does not clear its own floor by a usable margin',
    _u5['best_model_ap']-_u5['prevalence']<0.05,True)
chk('primase has no resolved site',_st['HSV1:UL52']['site_resolved'],0)
chk('and ranks below its own floor',
    _u52['best_model_ap']<_u52['prevalence'],True)

# ---- prose claims with no table behind them
import sys as _sys
_sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p4_01_metrics import average_precision                     # noqa: E402
preds=R('data/processed/model_predictions_primary_tier_A.tsv')
# 2.7: what position blocking does and does not separate.
_rows=[r for r in mod if r['tier']=='A']
_blk=lambda r:(r['virus'],r['gene'],int(r['position'])//50)
_near=_split=0; _min=None
for _i in range(len(_rows)):
    for _j in range(_i+1,len(_rows)):
        a,b=_rows[_i],_rows[_j]
        if a['virus']!=b['virus'] or a['gene']!=b['gene']: continue
        _d=abs(int(a['position'])-int(b['position']))
        if _d<=50:
            _near+=1
            if _blk(a)!=_blk(b):
                _split+=1
                if _min is None or _d<_min: _min=_d
chk('prose same-gene pairs within 50 residues',_near,356)
chk('prose such pairs in different blocks',_split,139)
chk('prose closest pair across a block boundary',_min,3)

# 2.8: the expected average precision of a label-independent ranking, which
# the text states is above prevalence rather than equal to it.
import numpy as _np
_y=_np.zeros(119); _y[:87]=1.0
_rng=_np.random.default_rng(20261102)
_sim=_np.mean([average_precision(_y,_rng.random(119)) for _ in range(20000)])
chk('prose simulated E[AP] above prevalence',round(float(_sim),3),0.741,0.0021)
chk('prose prevalence it is compared with',round(87/119.0,4),0.7311,0.0001)

# 3.6.2: the dispersion figures that distinguish the two kinds of failure.
_pred={c:_np.array([float(r[c]) for r in preds]) for c in preds[0] if '|' in c}
_obs=_np.array([float(r['log10_fc']) for r in preds])
chk('prose observed log10 FC sd',round(float(_obs.std()),2),0.76,0.005)
_fr=_pred['position_blocks|baseline:frequency_only|ridge']
_co=_pred['position_blocks|baseline:conservation_only|ridge']
chk('prose frequency prediction sd',round(float(_fr.std()),2),0.82,0.005)
chk('prose frequency prediction min',round(float(_fr.min()),1),-8.0,0.05)
chk('prose frequency prediction max',round(float(_fr.max()),1),1.0,0.05)
chk('prose frequency distinct values',len(set(_np.round(_fr,10))),17)
chk('prose conservation prediction sd',round(float(_co.std()),2),0.15,0.005)
chk('prose observed never below -0.05',bool(_obs.min()>-0.05),True)

# 3.8.6: how much training data the buffer removes.
_d=[d for v in buf['models'].values() for d in v['training_rows_dropped_per_fold']]
chk('prose buffer drops at least',min(_d),10)
chk('prose buffer drops at most',max(_d),36)
chk('prose buffer median drop',buf['median_training_rows_dropped_per_fold'],19)


# 3.7.1: the full model's transfer is estimator-dependent, so the paragraph
# may not say it fails outright, and the table must carry both estimators.
_cvd=cv['label_sets']['primary_tier_A']['directions']
_hon=_cvd['HSV2_to_HSV1']['models']
chk('3.7.1 full ridge is below the floor in the honest direction',
    bool(_hon['full_model']['average_precision']
         < _hon['structure_only']['prevalence']),True)
chk('3.7.1 full forest is above it',
    bool(_hon['full_model_forest']['average_precision']
         > _hon['structure_only']['prevalence']),True)
chk('3.7.1 full forest honest lift',
    round(_hon['full_model_forest']['ap_lift_over_prevalence'],3),0.189,0.0006)
chk('3.7.1 gap to the best structure-only AP',
    bool(max(_hon['structure_only']['average_precision'],
             _hon['structure_only_forest']['average_precision'])
         - _hon['full_model_forest']['average_precision'] < 0.03),True)
chk('3.7.1 paragraph scopes the collapse to the forest',
    bool(re.search(r'full model transfers only as a\s*forest',PAPERTEXT)),True)
chk('3.7.1 paragraph does not say the full model fails outright',
    'The full model does not transfer' in PAPERTEXT,False)
_nd=sum(1 for _dd in _cvd.values() for _k,_v in _dd['models'].items()
        if _k in ('structure_only','structure_only_forest','full_model',
                  'full_model_forest') and not _v['threshold_degenerate'])
chk('3.7.1 non-degenerate entries among the eight reported',_nd,3)
chk('3.7.1 paragraph states that count',
    bool(re.search(r'Three of the eight entries are non-degenerate',
                   PAPERTEXT)),True)
chk('T14 caption no longer claims one model',
    'Cross-virus transfer ability for the structure-only model' in PAPERTEXT,
    False)
chk('T14 caption names both models',
    bool(re.search(r'Table 14: Cross-virus transfer, both estimators of the '
                   r'structure-only and\s*the full model',PAPERTEXT)),True)

# 3.7.2: the structure ceiling and the alternatives' ceiling are
# label-set-specific, so each bound is read out of the JSON per set.
_hol=J('reports/phase4/temporal_holdout.json')['label_sets']
_best={}
for _ls in ('primary_tier_A','secondary_all_tiers'):
    _s=[];_a=[]
    for _y,_n in sorted(_hol[_ls]['cutoffs'].items()):
        _ms=_n['models']
        _sv=max(v['ap_lift_over_prevalence'] for k,v in _ms.items()
                if k.startswith('structure_only'))
        _av=max(v['ap_lift_over_prevalence'] for k,v in _ms.items()
                if not k.startswith('structure_only'))
        _s.append((_y,_sv));_a.append((_y,_av))
        chk('3.7.2 %s %s structure leads'%(_ls,_y),bool(_sv>_av),True)
    _best[_ls]=(dict(_s),dict(_a))
chk('3.7.2 primary structure floor',round(min(_best['primary_tier_A'][0].values()),3),
    0.171,0.0006)
chk('3.7.2 secondary structure floor',
    round(min(_best['secondary_all_tiers'][0].values()),3),0.253,0.0006)
chk('3.7.2 primary alternative ceiling under 0.169',
    bool(max(_best['primary_tier_A'][1].values())<0.169),True)
chk('3.7.2 secondary cut-offs whose best alternative exceeds 0.169',
    sum(1 for v in _best['secondary_all_tiers'][1].values() if v>0.169),4)
chk('3.7.2 secondary best alternative at 2005',
    round(_best['secondary_all_tiers'][1]['2005'],3),0.230,0.0006)
chk('3.7.2 secondary best alternative at 2015',
    round(_best['secondary_all_tiers'][1]['2015'],3),0.204,0.0006)
chk('3.7.2 secondary narrowest margin',
    round(min(_best['secondary_all_tiers'][0][y]-_best['secondary_all_tiers'][1][y]
              for y in _best['secondary_all_tiers'][0]),3),0.023,0.0006)
chk('3.7.2 paragraph scopes the 0.169 ceiling to the primary set',
    bool(re.search(r'ceiling on the alternatives is a primary-set statement',
                   PAPERTEXT)),True)
chk('3.7.2 paragraph no longer claims it for every split',
    'while no alternative exceeds +0.169 at any split' in PAPERTEXT,False)

# 3.7.2 Table 16 arms: structure does not lead in the corrected arms at 2015.
def _lead(_ms):
    _g={}
    for _k,_v in _ms.items():
        _g.setdefault(_k.replace('_forest',''),[]).append(
            _v['ap_lift_over_prevalence'])
    return max((max(_v),_k) for _k,_v in _g.items())
_armnames=('same_rows_committed_labels','models')
_slead=[]
for _y in sorted(leak):
    for _arm in _armnames:
        _ms=leak[_y]['corrected_arm'][_arm]
        if _lead(_ms)[1]=='structure_only': _slead.append((_y,_arm))
chk('3.7.2 corrected arms where structure leads',len(_slead),8)
chk('3.7.2 cut-offs where it leads both corrected arms',
    sorted({y for y,_ in _slead}),['2005','2008','2010','2012'])
for _arm in _armnames:
    _l=_lead(leak['2015']['corrected_arm'][_arm])
    chk('3.7.2 2015 %s leader'%_arm,_l[1],'conservation_only')
    chk('3.7.2 2015 %s leading lift'%_arm,round(_l[0],3),0.158,0.0006)
    chk('3.7.2 2015 %s structure best'%_arm,
        round(max(v['ap_lift_over_prevalence'] for k,v in
                  leak['2015']['corrected_arm'][_arm].items()
                  if k.startswith('structure_only')),3),
        0.136 if _arm=='same_rows_committed_labels' else 0.135,0.0006)
chk('3.7.2 paragraph names the 2015 exception',
    bool(re.search(r'leading\s*feature group in every arm at four of the five '
                   r'cut-offs, but not at 2015, where\s*conservation leads '
                   r'both corrected arms',PAPERTEXT)),True)
chk('3.7.2 paragraph no longer claims every arm at every cut-off',
    'Structure remains the leading feature group in every arm at every' in
    PAPERTEXT.replace('  ',' '),False)

# 3.7.2 the frequency arm: identical in all three arms at three cut-offs only.
_fr={}
for _y in sorted(leak):
    _ca=leak[_y]['corrected_arm']
    _fr[_y]=(tem[_y]['models']['frequency_only']['ap_lift_over_prevalence'],
             _ca['same_rows_committed_labels']['frequency_only']
             ['ap_lift_over_prevalence'],
             _ca['models']['frequency_only']['ap_lift_over_prevalence'])
chk('3.7.2 cut-offs where frequency is identical in all three arms',
    sorted(y for y,v in _fr.items() if len(set(v))==1),
    ['2010','2012','2015'])
chk('3.7.2 2008 committed equals pre-cut-off',
    bool(_fr['2008'][0]==_fr['2008'][2]),True)
chk('3.7.2 2008 middle arm differs',
    bool(_fr['2008'][1]!=_fr['2008'][0]),True)
chk('3.7.2 2005 frequency committed',round(_fr['2005'][0],3),-0.006,0.0006)
chk('3.7.2 2005 frequency same rows',round(_fr['2005'][1],3),-0.014,0.0006)
chk('3.7.2 2005 frequency pre-cut-off',round(_fr['2005'][2],3),0.038,0.0006)
chk('3.7.2 2005 rows without a pre-cut-off number',
    leak['2005']['n_train_without_pre_cutoff_record'],2)
chk('3.7.2 paragraph no longer claims four unchanged cut-offs',
    'Frequency is unchanged at four of' in PAPERTEXT.replace('  ',' '),False)
chk('3.7.2 paragraph lists the three identical arms',
    bool(re.search(r"Frequency's lift is identical in all\s*three arms at "
                   r"2010, 2012 and 2015",PAPERTEXT)),True)

# 3.7.2 the DOI count belongs to the catalogue, not to the 235.
_dyr=J('data/raw/doi_years.json')
_dy={d:v for d,v in _dyr['years'].items() if v.get('year')}
chk('3.7.2 resolved DOIs in the catalogue',len(_dy),89)
chk('3.7.2 publishers behind them',len({v['publisher'] for v in _dy.values()}),10)
_nrm=importlib.import_module('p4_06_doi_years').normalise
_db=[r for r in R('data/raw/herpesdrg-db.tsv')
     if r['status']=='A' and r['virus'] in ('HSV1','HSV2')]
for _lab,_tiers,_nd,_np_,_nn in (('235',('A','B','C'),67,9,235),
                                 ('119',('A',),52,9,119)):
    _keys={(r['virus'],r['gene'],r['aa_change']) for r in mod
           if r['tier'] in _tiers}
    chk('3.7.2 modelled variants in the %s set'%_lab,len(_keys),_nn)
    _used={_nrm(r['ref_doi']) for r in _db
           if (r['virus'],r['gene'],r['aa_change']) in _keys}
    _used={d for d in _used if d in _dy}
    chk('3.7.2 DOIs behind the %s set'%_lab,len(_used),_nd)
    chk('3.7.2 publishers behind the %s set'%_lab,
        len({_dy[d]['publisher'] for d in _used}),_np_)
chk('3.7.2 paragraph attributes the 89 to the catalogue',
    bool(re.search(r'All 89 distinct study\s*DOIs in the active catalogue',
                   PAPERTEXT)),True)
chk('3.7.2 paragraph gives the 235 their own counts',
    bool(re.search(r'The 235 themselves draw on 67 of those DOIs across 9\s*'
                   r'publishers, and the 119 primary variants on 52',
                   PAPERTEXT)),True)
chk('3.7.2 opening says in or before the cut-off',
    bool(re.search(r'train on mutations characterised in or\s*before a '
                   r'cut-off year',PAPERTEXT)),True)


# 3.8 opening: the subsections that are tests, and the two that are not.
chk('3.8 names five artefact mechanisms tested',
    bool(re.search(r'Five distinct ways in which an apparent '
                   r'resistance-prediction result can be an artefact were '
                   r'tested directly',PAPERTEXT)),True)
chk('3.8 no longer counts four',
    'Four distinct ways in which an apparent' in PAPERTEXT,False)

# 3.8.1: the quoted null range is eight models in one scheme, and every
# figure in that subsection is the permutation arm's fixed-alpha ridge.
_lg=aud['leave_one_gene_out']['permutation_tests']
_pb=aud['position_blocks']['permutation_tests']
chk('models permuted under leave-one-gene-out',len(_lg),8)
chk('model-scheme pairs permuted in all',len(_lg)+len(_pb),16)
chk('3.8.1 lowest leave-one-gene-out null',
    round(min(v['null_mean'] for v in _lg.values()),3),-0.294,0.0006)
chk('3.8.1 highest leave-one-gene-out null',
    round(max(v['null_mean'] for v in _lg.values()),3),-0.159,0.0006)
chk('3.8.1 says eight models under that scheme',
    bool(re.search(r'Across the eight models\s*run under that scheme — '
                   r'sixteen model–scheme pairs were permuted in all',
                   PAPERTEXT)),True)
chk('3.8.1 no longer calls them eight model-scheme combinations',
    'Across the eight\nmodel–scheme combinations tested' in PAPERRAW,False)
chk('neither weaker group has a forest null',
    sorted(k for k in _lg if k.startswith(('frequency','conservation'))),
    ['conservation_only','frequency_only'])
chk('3.8.1 scopes its figures to the fixed-alpha ridge',
    bool(re.search(r'Every figure in this subsection other than the '
                   r'BLOSUM62-only \$\\rho\$ below is\s*the fixed-\$\\alpha\$ '
                   r'ridge',PAPERTEXT)),True)
# The exception is load-bearing: BLOSUM is the one group the permutation arm
# never fitted, so its rho is a tuned figure and the blanket claim was false.
chk('BLOSUM has no permutation null under either scheme',
    [s for s in ('leave_one_gene_out','position_blocks')
     if 'blosum_only' in aud[s]['permutation_tests']],[])
chk('the BLOSUM ridge 3.8.1 quotes is the tuned fit',
    round(J('reports/phase4/metrics_summary.json')['label_sets']
          ['primary_tier_A']['schemes']['leave_one_gene_out']['models']
          ['baseline:blosum_only|ridge']['spearman'],3),-0.254,0.0006)
chk('3.8.1 no longer claims the arm for every figure',
    'Every figure in this subsection is the' in PAPERTEXT,False)
# Section 4 kept 3.8.2's abandoned wording for the same gap.
chk('section 4 no longer calls the gap zero',
    'makes a gap of zero mean what it appears to mean' in PAPERTEXT,False)
chk('section 4 matches 3.8.2 on the gap',
    'makes a gap this small mean what it appears to mean' in PAPERTEXT,True)
# The tuned conservation forest ranks the target the other way, which is why
# the scope matters rather than being a formality.
_mt=J('reports/phase4/metrics_summary.json')['label_sets']['primary_tier_A']
for _s,_v in (('leave_one_gene_out',0.249),('position_blocks',0.105)):
    chk('tuned conservation forest, %s'%_s,
        round(_mt['schemes'][_s]['models']
              ['baseline:conservation_only|forest']['spearman'],3),_v,0.0006)
chk('3.8.1 quotes both of those',
    bool(re.search(r'\+0\.249 under leave-one-gene-out, \+0\.105 under '
                   r'position blocks',PAPERTEXT)),True)
# Table 13 is prevalence, so the sentence quotes the means the metric uses.
_gm={}
for r in mod:
    if r['tier']=='A':
        _gm.setdefault(r['virus']+':'+r['gene'],[]).append(float(r['log10_fc']))
_gmean={k:sum(v)/len(v) for k,v in _gm.items()}
chk('lowest per-gene mean log10 fold change',
    round(min(_gmean.values()),2),0.58,0.006)
chk('highest per-gene mean log10 fold change',
    round(max(_gmean.values()),2),1.34,0.006)
chk('and it is HSV-2 UL23 and HSV-1 UL5',
    [min(_gmean,key=_gmean.get),max(_gmean,key=_gmean.get)],
    ['HSV2:UL23','HSV1:UL5'])
chk('3.8.1 no longer cites Table 13 for the means',
    'and Table 13 shows they differ substantially' in PAPERTEXT,False)

# 3.8.2: how many gaps are negative, the true extremes, and what the
# intervals are. The bound was quoted as -0.015 while the extreme is -0.0152.
_gaps=[v['average_precision']['gap_random_minus_matched']
       for s in cg['schemes'].values() for v in s.values()]
_arms=[v['average_precision'][a]['ci95']
       for s in cg['schemes'].values() for v in s.values()
       for a in ('random','matched')]
_w=sorted(hi-lo for lo,hi in _arms)
chk('matched-negative gaps',len(_gaps),8)
chk('gaps that are negative',sum(1 for g in _gaps if g<0),5)
chk('the most negative gap',round(min(_gaps),4),-0.0152,0.00006)
chk('the most positive gap',round(max(_gaps),4),0.0023,0.00006)
chk('narrowest arm interval',round(_w[0],3),0.144,0.0006)
chk('widest arm interval',round(_w[-1],3),0.242,0.0006)
chk('median arm half-width',round((_w[7]+_w[8])/4,3),0.101,0.0006)
chk('the draws behind each interval',cg['n_draws'],100)
chk('3.8.2 counts five negative gaps',
    bool(re.search(r'and five\s*of the eight are negative',PAPERTEXT)),True)
chk('3.8.2 no longer counts four',
    'four of the eight are negative' in PAPERTEXT,False)
chk('3.8.2 quotes the unrounded extremes',
    bool(re.search(r'spanning\s*−0\.0152 to \+0\.0023',PAPERTEXT)),True)
chk('3.8.2 no longer calls the intervals bootstrap intervals',
    'against bootstrap intervals roughly 0.1 wide on each arm' in PAPERTEXT,
    False)
chk('3.8.2 says what the interval is',
    bool(re.search(r'2\.5th to 97\.5th percentile of\s*the average precision '
                   r'across the 100 subsampling draws',PAPERTEXT)),True)

# 3.8.3: 0.848 belongs to one estimator under one scheme.
_e={}
for _s in ('position_blocks','leave_one_gene_out'):
    for _k in ('ridge','forest'):
        _e[(_s,_k)]=_mt['schemes'][_s]['models'][
            'baseline:esm_only|%s'%_k]['average_precision']
chk('ESM-2 ridge AP under position blocks',round(_e[('position_blocks','ridge')],3),0.848,0.0006)
chk('ESM-2 ridge AP under leave-one-gene-out',round(_e[('leave_one_gene_out','ridge')],3),0.796,0.0006)
chk('ESM-2 forest AP under leave-one-gene-out',round(_e[('leave_one_gene_out','forest')],3),0.848,0.0006)
chk('3.8.3 names the estimator and scheme behind 0.848',
    bool(re.search(r'as a ridge under position blocks it\s*reaches average '
                   r'precision 0\.848',PAPERTEXT)),True)
chk('3.8.3 states how the residualisation was fitted',
    bool(re.search(r'fitted once on all 119 rows, with medians imputed for'
                   r'\s*the six variants',PAPERTEXT)),True)

# 3.8.4: the two structural pairs the NaN bug had hidden, and the bounds
# that make the circularity defence rather than the absence of a row.
_cm=cg['correlation_matrix']
_prs={(p['a'],p['b']):p for p in _cm['pairs_above_0.5']}
chk('pairs at or above 0.5',len(_prs),9)
chk('structural pairs among them',
    sorted(k for k in _prs if 'struct' in k[0] or 'struct' in k[1]),
    [('esm_masked_marginal','struct_dist_to_ligand'),
     ('esm_ref_logprob','struct_dist_to_ligand')])
_P=lambda k: _prs.get(k,{}).get('spearman','pair absent')
chk('distance against the ESM-2 reference log-probability',
    _P(('esm_ref_logprob','struct_dist_to_ligand')),-0.6139,0.00006)
chk('distance against the ESM-2 masked marginal',
    _P(('esm_masked_marginal','struct_dist_to_ligand')),0.6040,0.00006)
for _k,_p in _prs.items():
    chk('rows behind %s/%s'%_k,_p.get('n_complete'),
        113 if ('struct' in _k[0] or 'struct' in _k[1]) else 119)
# The matrix itself: no feature may be missing its own diagonal, which is
# what the propagated NaN looked like.
_cmx=list(csv.reader(open('data/processed/feature_correlation_matrix.tsv',
                          encoding='utf-8'),delimiter='\t'))
_hdr=_cmx[0][1:]
_blank=[r[0] for r in _cmx[1:] if r[1+_hdr.index(r[0])]=='']
chk('features with no self-correlation',_blank,[])
chk('blank cells anywhere in the matrix',
    sum(1 for r in _cmx[1:] for c in r[1:] if c==''),0)
# A blank cell is the defect two checks above report, so it is skipped
# here rather than killing the run before those failures are printed.
_val={(r[0],_hdr[i]):float(c) for r in _cmx[1:] for i,c in enumerate(r[1:])
      if c!=''}
_mx=lambda ks: max([abs(_val[k]) for k in ks if k in _val] or [None])
_st=[f for f in _hdr if f.startswith('struct')]
_sc=_mx([(a,b) for a in _st for b in _hdr if b.startswith('cons')])
chk('strongest structure-conservation correlation',
    round(_sc,4) if _sc is not None else 'not computed',0.2723,0.00006)
_sf=_mx([(a,b) for a in _st for b in _hdr if b.startswith('freq')])
chk('strongest structure-frequency correlation',
    round(_sf,4) if _sf is not None else 'not computed',0.1587,0.00006)
chk('the other conservation feature against frequency',
    round(_val[('cons_site_coverage','freq_frequency')],4),-0.0299,0.00006)
chk('3.8.4 no longer says no structural feature appears',
    'no structural feature appears in this list at all' in PAPERTEXT,False)
chk('3.8.4 names the structural pairing',
    bool(re.search(r'The only structural entries in the list pair with '
                   r'ESM-2',PAPERTEXT)),True)
chk('3.8.4 bounds structure against conservation and frequency',
    bool(re.search(r'no\s*structural feature reaches \$\|\\rho\|\$ = 0\.28 '
                   r'against either conservation feature\s*or 0\.16 against '
                   r'any frequency feature',PAPERTEXT)),True)
chk('3.8.4 separates the two conservation features',
    bool(re.search(r'`cons_site_coverage`, is uncorrelated with frequency at '
                   r'−0\.030',PAPERTEXT)),True)

# 3.8.5: the positive position-block nulls are not only the forests.
_pos=sorted(((v['null_mean'],k) for k,v in _pb.items() if v['null_mean']>0),
            reverse=True)
chk('positive position-block nulls',len(_pos),5)
chk('the three largest are the forests',
    [k for _,k in _pos[:3]],
    ['structure_only_forest','esm_only_forest','full_model_forest'])
chk('and the two ridges that are also positive',
    sorted(k for _,k in _pos[3:]),['esm_only','structure_only'])
chk('structure-only ridge null',round(_pb['structure_only']['null_mean'],3),
    0.020,0.0006)
chk('esm-only ridge null',round(_pb['esm_only']['null_mean'],3),0.027,0.0006)
chk('3.8.5 no longer confines the positive nulls to the forests',
    'small, positive and confined to the forest variants' in PAPERTEXT,False)
chk('3.8.5 names the two positive ridges',
    bool(re.search(r'with the structure-only and ESM-2 ridges slightly\s*'
                   r'positive as well \(\+0\.020 and \+0\.027\)',PAPERTEXT)),
    True)

# 3.8.6: the quoted margins switch estimator between the arms.
_bm=buf['models']
_f=_bm['baseline:frequency_only|ridge']
_mr=(_bm['baseline:structure_only|ridge']['unbuffered_ap']-_f['unbuffered_ap'],
     _bm['baseline:structure_only|ridge']['buffered_ap']-_f['buffered_ap'])
_mf=(_bm['baseline:structure_only|forest']['unbuffered_ap']-_f['unbuffered_ap'],
     _bm['baseline:structure_only|forest']['buffered_ap']-_f['buffered_ap'])
chk('ridge margin unbuffered',round(_mr[0],4),0.1565,0.00006)
chk('ridge margin buffered',round(_mr[1],4),0.1194,0.00006)
chk('forest margin unbuffered',round(_mf[0],4),0.1678,0.00006)
chk('forest margin buffered',round(_mf[1],4),0.0582,0.00006)
chk('3.8.6 quotes both within-estimator margins',
    bool(re.search(r'ridge margin moves \+0\.1565 to \+0\.1194 and the forest '
                   r'margin \+0\.1678 to\s*\+0\.0582',PAPERTEXT)),True)
chk('the best structural model changes estimator between the arms',
    [max(('ridge','forest'),
         key=lambda e: _bm['baseline:structure_only|%s'%e][a])
     for a in ('unbuffered_ap','buffered_ap')],['forest','ridge'])
chk('3.8.6 says the estimator changes',
    bool(re.search(r'the best structural model is not the same estimator in '
                   r'the two\s*arms, the forest unbuffered and the ridge '
                   r'buffered',PAPERTEXT)),True)
chk('3.8.6 no longer calls the cost roughly a third',
    'flatters structure by roughly a third\nof its margin' in PAPERRAW,False)
chk('models rerun with the buffer',len(_bm),6)
chk('3.8.7 scopes its claim to those six',
    bool(re.search(r'\*\*Every one of the six moves by less than 0\.015',
                   PAPERTEXT)),True)

# Sections 4 and 5. Neither gate read either section's prose against a source,
# so the tie-handling fix of Section 5 left Section 4 asserting the opposite of
# Table 12, and a two-gene summary transposed its genes.

# 4: the frequency baseline is at its floor under position blocks and below it
# only under leave-one-gene-out. Both figures are asserted so that quoting one
# without its scheme fails.
_fl=_mt['prevalence']
_fap={s:_mt['schemes'][s]['models']['baseline:frequency_only|ridge']
      ['average_precision'] for s in ('position_blocks','leave_one_gene_out')}
chk('the no-skill floor',round(_fl,3),0.731,0.0006)
chk('frequency ridge AP under position blocks',
    round(_fap['position_blocks'],3),0.748,0.0006)
chk('and its lift, which is positive',
    round(_fap['position_blocks']-_fl,3),0.017,0.0006)
chk('frequency ridge AP under leave-one-gene-out',
    round(_fap['leave_one_gene_out'],3),0.715,0.0006)
chk('and its lift, which is negative',
    round(_fap['leave_one_gene_out']-_fl,3),-0.016,0.0006)
chk('4 no longer says frequency scores below its own floor',
    'Population frequency does not predict phenotype; it scores below its own'
    in PAPERTEXT,False)
chk('4 scopes the floor claim to the scheme',
    bool(re.search(r'it sits at its own no-skill\s*floor under position '
                   r'blocks, which carries the headline results — 0\.748 '
                   r'against\s*a floor of 0\.731',PAPERTEXT)),True)
chk('4 gives the other scheme too',
    bool(re.search(r'below that floor under leave-one-gene-out, at 0\.715',
                   PAPERTEXT)),True)

# 5: the 0.0137 shift is HSV-2 UL23 T270P. The indel-prone stretch is the
# twelve small shifts in HSV-2 UL52.
_msa=J('reports/phase4/msa_sensitivity.json')
_moved=[(g,x) for g,v in _msa['genes'].items() for x in v['shared_but_moved']]
_big=max(_moved,key=lambda gx: abs(gx[1]['delta_freq']))
chk('variants that move at all',len(_moved),21)
chk('the largest shift',abs(_big[1]['delta_freq']),0.0137,0.00006)
chk('the gene it is in',_big[0],'HSV2:UL23')
chk('the variant it is',_big[1]['variant'],'T270P')
chk('its two counts',[_big[1]['pairwise']['count'],_big[1]['msa']['count']],
    [5,3])
chk('the next largest shift anywhere',
    round(max(abs(x['delta_freq']) for g,x in _moved if x is not _big[1]),4),
    0.0054,0.00006)
_u52=[x for g,x in _moved if g=='HSV2:UL52']
chk('shifts in the HSV-2 UL52 stretch',len(_u52),12)
_pos=[int(''.join(c for c in x['variant'][1:-1] if c.isdigit()))
      for x in _u52]
chk('and the positions they span',[min(_pos),max(_pos)],[574,600])
chk('the UL52 stretch is not where the largest shift is',
    round(max(abs(x['delta_freq']) for x in _u52),4),0.0054,0.00006)
chk('5 no longer puts the 0.0137 shift in HSV-2 UL52',
    'with a largest frequency shift of 0.0137 confined almost entirely to one '
    'indel-prone stretch of HSV-2 UL52' in PAPERTEXT,False)
chk('5 names the variant behind 0.0137',
    bool(re.search(r'The largest frequency shift anywhere is 0\.0137, in '
                   r'HSV-2\s*UL23 T270P',PAPERTEXT)),True)
chk('5 bounds every other shift and locates the stretch',
    bool(re.search(r'other shift is at most 0\.0054, and twelve of the 21 '
                   r'that move at all lie in one\s*indel-prone stretch of '
                   r'HSV-2 UL52 between positions 574 and 600',PAPERTEXT)),
    True)

# 5: the year attaches to a mutation, as 3.7.2 states and the hold-out builds.
chk("5 no longer calls it a study's year",
    "a study's year is the earliest among its references" in PAPERTEXT,False)
chk("5 and 3.7.2 agree that it is a mutation's",
    PAPERTEXT.count("mutation's year is the earliest among its references"),2)

# 4, 3.6.1 and 5 describe two different kinds of missing structure, and had
# been using one phrase for both. UL52's distances are populated; the six
# unflagged rows are the empty ones, and they are Table 19's denominator.
_st=J('reports/phase3/structure_summary.json')['HSV1:UL52']
chk('the ligand atoms in 9nnp',_st['n_ligand_atoms'],143)
chk('and the contacts primase has with them',_st['n_contacts'],0)
chk('which is why its site is unresolved',_st['site_resolved'],0)
_a=[r for r in mod if r['tier']=='A']
_u=[r for r in _a if r['struct_site_resolved'] in ('','NA')]
chk('primary labels with no resolved-site flag',len(_u),6)
chk('they carry no distance or accessibility either',
    sorted({(r['struct_dist_to_ligand'],r['struct_rsa']) for r in _u}),
    [('','')])
chk('so 119 less those six is Table 19 denominator',len(_a)-len(_u),113)
_l52=[r for r in _a if r['gene']=='UL52']
chk('UL52 primary labels',len(_l52),6)
chk('all flagged unresolved',sorted({r['struct_site_resolved'] for r in _l52}),
    ['0'])
chk('yet every one carries a distance',
    [r for r in _l52 if r['struct_dist_to_ligand'] in ('','NA')],[])
chk('the lowest of them',
    round(min(float(r['struct_dist_to_ligand']) for r in _l52),2),18.63,0.006)
chk('the highest of them',
    round(max(float(r['struct_dist_to_ligand']) for r in _l52),2),38.46,0.006)
chk('3.6.1 no longer says the feature has nothing to measure',
    'for primase the ligand-distance feature genuinely' in PAPERTEXT,False)
chk('3.6.1 says it is populated and uninformative',
    bool(re.search(r'The feature is populated and uninformative rather than '
                   r'absent',PAPERTEXT)),True)
chk('3.6.1 names the atoms and the contact test behind that',
    bool(re.search(r'`9nnp` holds 143 ligand atoms, but no residue of the\s*'
                   r'primase chain comes within 5 Å of any of them',
                   PAPERTEXT)),True)
chk('4 no longer says the feature measures nothing',
    'the ligand-distance feature measures nothing' in PAPERTEXT,False)
chk('4 says what it returns instead',
    bool(re.search(r'the ligand-distance feature returns a\s*distance to a '
                   r'ligand elsewhere in the structure',PAPERTEXT)),True)
chk('5 links the six unflagged rows to the imputation and to Table 19',
    bool(re.search(r'median-imputed wherever a structural feature\s*is used, '
                   r'and they are the reason the structural correlations of '
                   r'Table 19 are\s*measured on 113 rows rather than 119',
                   PAPERTEXT)),True)

# 3.6.1's mechanistic paragraph said the same thing the two fixed above it
# said, in the same imprecise way: the feature returns a number, and what it
# lacks is a ligand bound to this chain's own site.
chk('3.6.1 no longer says the feature measures nothing there either',
    'where no ligand defines the site the feature measures nothing' in
    PAPERTEXT,False)
chk('3.6.1 says what the distance is to instead',
    bool(re.search(r"where no ligand binds the chain's own site the\s*distance "
                   r'it returns is to one elsewhere in the structure',
                   PAPERTEXT)),True)
chk('and no document-wide copy of the old phrase survives in the paper',
    'the feature measures nothing' in PAPERTEXT,False)

# Section 6 and the Declarations. Neither had a check on any of this.

# 6: the 41 carry one kind of call and only one, so the hedge was unearned.
_pr=list(csv.DictReader(open('data/release/primary_reference_table.tsv',
                             encoding='utf-8'),delimiter='\t'))
_u41=[r for r in _pr if r['flag']=='unphenotyped_but_common']
chk('records behind the 41 common unphenotyped substitutions',len(_u41),118)
chk('and the substitutions they cover',
    len({(r['virus'],r['gene'],r['aa_change']) for r in _u41}),41)
chk('every one of those records is a qualitative call',
    sorted({r['value_kind'] for r in _u41}),['qualitative'])
chk('and every call is a polymorphism',
    sorted({r['value'] for r in _u41}),['Polymorphism'])
chk('6 no longer hedges that call',
    'a qualitative call, in almost every case a' in PAPERTEXT,False)
chk('6 states it over all 118 records',
    bool(re.search(r'a qualitative call, and in every one of the\s*118 records '
                   r'behind them that call is a polymorphism',PAPERTEXT)),True)

# Declarations: the release summary now carries the row count the paper
# claims, for the three tables the release stage writes. The other two
# released tables are written later and carry no digest, which is disclosed
# rather than glossed.
_rs=J('reports/phase4/release_summary.json')['files']
chk('tables the release stage digests',sorted(_rs),
    ['data/release/accession_list.tsv',
     'data/release/master_variant_table.tsv',
     'data/release/reclassification_table.tsv'])
for _f,_n in (('accession_list',1143),('master_variant_table',1263),
              ('reclassification_table',644)):
    _k='data/release/%s.tsv'%_f
    chk('%s digest recorded'%_f,len(_rs[_k]['sha256']),64)
    chk('%s byte count recorded'%_f,_rs[_k]['bytes'],
        os.path.getsize(os.path.join('data','release',_f+'.tsv')))
    chk('%s row count recorded'%_f,_rs[_k].get('rows','no rows key'),_n)
    chk('%s rows agree with the file'%_f,_rs[_k].get('rows'),
        sum(1 for _ in open('data/release/%s.tsv'%_f,encoding='utf-8'))-1)
_reldir=sorted(f for f in os.listdir(os.path.join('data','release'))
               if f.endswith('.tsv'))
chk('tab-separated tables in data/release',len(_reldir),5)
chk('and the two that carry no digest',
    [f for f in _reldir if 'data/release/'+f not in _rs],
    ['primary_reference_table.tsv','tier_provenance_table.tsv'])
chk('the Declarations no longer claim all five are digested',
    'row count of each of the three release tables' in PAPERTEXT,False)
chk('they name the three that are',
    bool(re.search(r'row count of each of the three tables the release stage\s*'
                   r'deposits — the accession list, the master variant table '
                   r'and the reclassification\s*table',PAPERTEXT)),True)
chk('and disclose the two that are not',
    bool(re.search(r'The two provenance tables of Table 22 are written by '
                   r'later stages\s*and carry no digest',PAPERTEXT)),True)

# The funding statement had a quotation mark on the wrong side of the project
# number, which closed the project title twice.
chk('funding no longer opens a quote at the project number',
    'Project No." 3036' in PAPERRAW,False)
chk('the project title is quoted once and closed once',
    PAPERRAW.count('"Computational Approaches to Herpes Simplex Virus')
    +PAPERRAW.count('Innovations Engineering – Bioinformatics"'),2)

# Reference 53 was cut off at its first clause.
_t53=sorted({r['ref_title'] for r in _pr
             if r['ref_doi']=='10.7883/yoken.JJID.2018.176'})
chk('reference 53 has one recorded title',len(_t53),1)
chk('and it does not end at the kinase gene',
    _t53[0].endswith('Previously Reported'),True)
chk('the paper carries its second clause',
    'which were detected in the patients with intractable herpes simplex '
    'encephalitis previously reported' in PAPERTEXT,True)
chk('reference 53 no longer stops at the first clause',
    'in the viral thymidine kinase gene. Japanese Journal of' in PAPERTEXT,
    False)

# The reference list: one serial, one name, and one cited object per entry.
# Four entries cite the Journal of Infectious Diseases and one of them dropped
# the article, which is how doi_years.json records the 1998 Crossref title.
_jid=['10.1093/infdis/jix042','10.1086/315696','10.1086/606028',
      '10.1086/515626']
_rl=PAPERRAW[PAPERRAW.index('## References'):]
_lines=[l for l in _rl.split('\n') if re.match(r'^\d+\. ',l)]
chk('entries in the reference list',len(_lines),53)
for _d in _jid:
    _e=[l for l in _lines if 'doi:'+_d in l]
    chk('one entry carries %s'%_d,len(_e),1)
    chk('and it names the serial in full',
        'The Journal of Infectious Diseases.' in _e[0],True)
# Anchored on the serial field, which starts after the title's full stop, so
# that reference 53's Japanese Journal of Infectious Diseases is not caught.
chk('no entry drops the article from that serial',
    len([l for l in _lines
         if re.search(r'\. Journal of Infectious Diseases\.',l)]),0)
chk('and the Japanese serial is a different one, still present',
    len([l for l in _lines
         if '. Japanese Journal of Infectious Diseases.' in l]),1)
# Reference 18 is the proceedings version, and MANUSCRIPT had cited the
# preprint instead, so the two documents pointed at different objects.
_r18=[l for l in _lines if l.startswith('18. ')]
chk('reference 18 is Meier et al.',bool(_r18) and 'Meier J' in _r18[0],True)
chk('and cites the proceedings volume and pages',
    'Advances in Neural Information Processing Systems. 2021;34:29287\u2013'
    '29303' in _r18[0],True)

# Section 2.2 states that the retained set is accessions rather than
# demonstrably independent isolates, so the rest of the paper must not count
# the retained set in isolates.  "isolate" is legitimate for an evidence tier,
# a GenBank isolation source, a laboratory's patient sample and a reference
# title, so the guard is on the counting phrasings that contradicted 2.2.
chk('2.2 still states the independence limit',
    'these are retained accessions rather than demonstrably independent'
    ' isolates' in PAPERTEXT,True)
for _bad in ['analysed isolates','retained isolates','599 isolates',
             'these isolates','isolates with a recorded origin',
             'bootstrap over isolates','number of isolates',
             '300 isolates','253 HSV-1 UL23 isolates','239 isolates',
             'single-isolate variants','smaller isolate set',
             '465 isolates','further isolates','11 isolates',
             '33 isolates','ten isolates']:
    chk('the retained set is not counted as %r'%_bad,_bad in PAPERTEXT,False)
# The clinical-isolate senses must survive the sweep rather than be erased.
for _good in ['recovered from a resistant isolate',
              'sequenced from a\nclinical isolate',
              'Clinical isolate',
              "the isolate's background",
              'Serial isolate from an already-represented patient',
              'interpret a patient isolate']:
    chk('the clinical-isolate sense survives: %r'%_good,
        _good in PAPERRAW.replace('\r\n','\n'),True)

# Study-wide superlatives ranked results against each other on no stated
# criterion; each named one is gone and its scoped replacement is present.
for _sup in ['the cleanest result in the study',
             'the most persuasive single result in the study',
             'the most actionable output of the\nstudy',
             'the clearest priority for assay work',
             'its clearest\ncall to action',
             'the cleanest case',
             'reasonably common']:
    chk('no study-wide superlative %r'%_sup,
        _sup in PAPERRAW.replace('\r\n','\n'),False)
chk('3.7.2 scopes the structural result to five nested splits',
    'structure-only ranks first at all five cut-offs. Those are five'
    in PAPERTEXT,True)
chk('and names the margin conservation closes at 2015',
    'conservation essentially closes at 2015 (+0.169 against' in PAPERTEXT,True)
# Table 15's caption said the lift "exceeds the prevalence of the test set",
# which is a category error and false for frequency at 2005 (-0.006).
chk('table 15 caption describes a lift over the prevalence floor',
    'Table 15: Average-precision lift over the test-set prevalence floor'
    in PAPERTEXT,True)
chk('and no longer says the lift exceeds the prevalence',
    'the average-precision lift exceeds the prevalence' in PAPERTEXT,False)
_t15=[l for l in PAPERRAW.replace('\r\n','\n').split('\n')
      if l.startswith('| 2005 | 41')]
chk('because one table 15 cell is below its floor',
    bool(_t15) and '\u22120.006' in _t15[0],True)
# 3.5's heading claimed zero; HSV-2 UL5 carries H334R at 2/247.
chk('3.5 heading no longer claims the baseline is zero',
    '### 3.5 The helicase\u2013primase baseline is effectively zero'
    in PAPERTEXT,False)
chk('3.5 heading names the HSV-1 absence and the HSV-2 UL5 rate',
    '### 3.5 Catalogued helicase\u2013primase carriage is absent in HSV-1'
    ' and 0.8% in HSV-2 UL5' in PAPERTEXT,True)
# Epistemic verbs that asserted proof where the study measures.
for _v in ['thymidine kinase proved','markedly weaker',
           'we can demonstrate it',
           'substitution, establishing a pre-therapeutic baseline',
           'from these isolates, establishing a']:
    chk('no epistemic overclaim %r'%_v,_v in PAPERTEXT,False)
chk('the abstract records the helicase-primase baseline',
    'substitution, recording a pre-therapeutic baseline' in PAPERTEXT,True)
chk('3.3 bounds "common" by the 5% the sentence then uses',
    'is both common (>5%) and strongly resistant by measurement' in PAPERTEXT,
    True)

# The Declarations point at the file that consolidates the identifiers,
# so that the paper carries the upstream pins and the reader can find the
# digests and the environment without them being restated in prose.
chk('the declarations point at the reproducibility file',
    '`REPRODUCIBILITY.md` collects those identifiers in one place'
    in PAPERTEXT,True)
chk('that file exists',
    os.path.exists(os.path.join(ROOT,'REPRODUCIBILITY.md')),True)
# The paper pins the upstream catalogue, which is a live repository, and must
# keep doing so: the commit hash and the MD5 are what identify the data read.
chk('the paper pins the catalogue commit','commit `22fc186`' in PAPERTEXT,True)
chk('and its MD5','MD5 `d78ad69a' in PAPERTEXT,True)
chk('and its retrieval timestamp','retrieved 2026-11-01T19:30:05Z' in PAPERTEXT,
    True)
for _q in ['queried 2026-11-01T20:02:36Z','2026-11-01T20:07:23Z']:
    chk('and the frozen query timestamp %r'%_q,_q in PAPERTEXT,True)
# It carries no commit hash of its own, which would be circular and useless
# without the repository URL that is still unresolved.
_own=[m for m in re.findall(r'commit `([0-9a-f]{7,40})`',PAPERRAW)
      if not m.startswith('22fc186')]
chk('the paper cites no commit of this repository',len(_own),0)

# The sweep's negative checks were enumerated lowercase prose phrases, so a
# capitalised header cell and the per-record senses walked through.  These are
# patterns rather than a list, which is what makes the class closed.
_hdr=[l for l in PAPERRAW.replace('\r\n','\n').split('\n')
      if re.search(r'\|\s*Isolates\s*\|',l)]
chk('no table header counts the retained set in Isolates',_hdr,[])
# PAPERTEXT is line-joined, so a phrase split across a newline is caught here
# and would not have been caught in the raw text.
for _per in ['isolate protein','isolate codon','isolate coding',
             'a single isolate','each isolate']:
    chk('no per-record isolate sense %r'%_per,_per in PAPERTEXT,False)
# The clinical-isolate senses must still be there afterwards.
for _keep in ['Clinical isolate','recovered from a resistant isolate',
              'interpret a patient isolate',
              'Serial isolate from an already-represented patient']:
    chk('the clinical sense %r survives'%_keep,_keep in PAPERTEXT,True)

# Every path in the Declarations and in Table 22 is repository-relative, so
# the section has to say what they are relative to.  The repository URL and the
# archive DOI are not resolved yet, so the slots are reserved in the paper's
# own convention for unresolved metadata and gated by shape rather than value:
# a check that matched the literal placeholder would fail the moment the slot
# was filled, which would train the author to delete the check.
_av=PAPERTEXT[PAPERTEXT.index('### Data and code availability'):]
_av=_av[:_av.index('### Author contributions')]
chk('the availability section reserves a repository slot',
    bool(re.search(r'project repository\s+at (\[REPOSITORY URL\]|https://\S+),',
                   _av)),True)
chk('and an archive DOI slot',
    bool(re.search(r'archived at (\[ARCHIVE DOI\]|doi:10\.\S+);',_av)),True)
chk('and anchors the paths it then gives',
    'relative to the repository root' in _av,True)
# A slot emptied rather than filled would otherwise read as a finished
# sentence with a gap in it.
chk('neither slot is left empty',
    bool(re.search(r'repository\s+at\s*,|archived at\s*;',_av)),False)

print('PASS %d   FAIL %d'%(len(OK),len(FAIL)))
print()
for tag,got,exp in FAIL: print('  FAIL  %-34s paper=%-12s source=%s'%(tag,got,exp))

# ================= extra coverage =================
X=[]
def chk2(tag,got,exp,tol=0.0):
    try: ok=abs(float(got)-float(exp))<=tol
    except (TypeError,ValueError): ok=str(got)==str(exp)
    X.append((tag,got,exp,ok))

# ---- T2 every cell: region rows by virus
REG={'United States':['USA'],
 'Africa (9 countries)':['Kenya','South Africa','Zambia','Senegal','Uganda','Tanzania','Mali','Burkina Faso','Zimbabwe','Namibia','Cameroon','Botswana','Rwanda','Malawi','Ghana','Nigeria'],
 'Asia (4 countries)':['China','India','Japan','South Korea','Thailand','Viet Nam','Vietnam','Singapore','Taiwan'],
 'South America (2 countries)':['Peru','Brazil','Argentina','Chile','Colombia'],
 'Europe (3 countries)':['United Kingdom','France','Germany','Netherlands','Italy','Spain','Sweden','Finland','Norway','Denmark','Russia','Poland','Belgium','Switzerland','Austria','Ireland']}
seen=Counter(cty(r) for r in wc)
for c in cells(2):
    lab=c[0].replace('**','').strip()
    if lab.startswith('Not recorded'):
        chk2('T2 notrec HSV1',num(c[1]),sum(1 for r in an if r['virus']=='HSV1' and not r['country'].strip()))
        chk2('T2 notrec HSV2',num(c[2]),sum(1 for r in an if r['virus']=='HSV2' and not r['country'].strip()))
        chk2('T2 notrec total',num(c[3]),len(an)-len(wc)); continue
    if lab not in REG: X.append(('T2 unknown row',lab,'',False)); continue
    S=set(REG[lab])
    h1=sum(1 for r in wc if r['virus']=='HSV1' and cty(r) in S)
    h2=sum(1 for r in wc if r['virus']=='HSV2' and cty(r) in S)
    chk2('T2 %s HSV1'%lab,num(c[1]),h1); chk2('T2 %s HSV2'%lab,num(c[2]),h2)
    chk2('T2 %s total'%lab,num(c[3]),h1+h2)
    chk2('T2 %s pct'%lab,num(c[4]),round(100*(h1+h2)/len(wc),1),0.06)
unmapped=[k for k in seen if not any(k in v for v in REG.values())]
chk2('T2 every country mapped',unmapped,[])
chk2('T2 region sum == recorded',sum(1 for r in wc if any(cty(r) in set(v) for v in REG.values())),len(wc))

# ---- T9 three alleles
by={r['virus']+':'+r['gene']+':'+r['aa_change']:r for r in rec}
for c in cells(9):
    m=re.match(r'.*UL23 (\w\d+\w)',c[0])
    if not m: X.append(('T9 unparsed row',c[0],'',False)); continue
    r=by['HSV1:UL23:'+m.group(1)]
    chk2('T9 %s freq'%m.group(1),num(c[1]),float(r['frequency']),0.0006)
    chk2('T9 %s carriers'%m.group(1),num(c[2]),float(r['count']))
    chk2('T9 %s studies'%m.group(1),num(c[3]),float(r['n_studies_carrying']))
    chk2('T9 %s share'%m.group(1),num(c[4]),float(r['max_study_share']),0.006)
    chk2('T9 %s loso'%m.group(1),num(c[5]),float(r['loso_min_freq']),0.0001)
    chk2('T9 %s fc'%m.group(1),num(c[6]),float(r['max_fold_change']),0.06)

# ---- T14 cross virus
dirmap={'HSV-2 \u2192 HSV-1':'HSV2_to_HSV1','HSV-1 \u2192 HSV-2':'HSV1_to_HSV2'}
CVD=cv['label_sets']['primary_tier_A']['directions']
def cvget(d,key):
    return CVD[d]
for c in cells(14):
    d=dirmap.get(c[0].replace('**',''))
    if not d: X.append(('T14 unknown dir',c[0],'',False)); continue
    node=cvget(d,None)
    chk2('T14 %s train'%d,num(c[1]),node.get('n_train'))
    chk2('T14 %s test'%d,num(c[2]),node.get('n_test'))
    chk2('T14 %s floor'%d,num(c[3]),node['models']['structure_only']['prevalence'],0.0006)
    M=node['models']
    chk2('T14 %s struct ridge'%d,num(c[4]),M['structure_only']['average_precision'],0.0006)
    chk2('T14 %s struct forest'%d,num(c[5]),M['structure_only_forest']['average_precision'],0.0006)
    chk2('T14 %s full ridge'%d,num(c[6]),M['full_model']['average_precision'],0.0006)
    if len(c)>7:
        chk2('T14 %s full forest'%d,num(c[7]),M['full_model_forest']['average_precision'],0.0006)
    else:
        X.append(('T14 %s full forest column'%d,'missing',
                  M['full_model_forest']['average_precision'],False))

nf=[x for x in X if not x[3]]
print()
print('EXTRA  PASS %d   FAIL %d'%(len(X)-len(nf),len(nf)))
for tag,got,exp,_ in nf: print('  FAIL  %-30s paper=%-14s source=%s'%(tag,got,exp))

if '--report' in sys.argv:
    i=sys.argv.index('--report')
    dest=sys.argv[i+1] if len(sys.argv)>i+1 else os.path.join(
        'reports','phase4','reconcile_report.tsv')
    rowset=([('table',t,g,e,'pass') for t,g,e in OK]
            +[('table',t,g,e,'FAIL') for t,g,e in FAIL]
            +[('cell',t,g,e,'pass' if ok else 'FAIL') for t,g,e,ok in X])
    with open(dest,'w',encoding='utf-8',newline='') as fh:
        w=csv.writer(fh,delimiter='\t',lineterminator='\n')
        w.writerow(['scope','check','paper_value','source_value','result'])
        for r in rowset: w.writerow([str(x) for x in r])
    print('%d checks written to %s'%(len(rowset),dest))

sys.exit(1 if (FAIL or nf) else 0)
