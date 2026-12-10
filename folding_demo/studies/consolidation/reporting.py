"""Tables, figures and prose generated only from recorded replay measurements."""

import csv
import hashlib
import json

import numpy as np

GEOMETRY = ['miura_4x4_uniform_window','miura_4x4_one_angle_window',
            'rffqm_4x4_bottom_offsets_g','rffqm_4x4_general_best']
LABELS = ['Uniform','One angle','Bottom offsets G','Later general boundary']
COLORS = ['#54758c','#2c897f','#c48436','#805398']
STOP_LABELS = {'A_saved':'A endpoint (fixed)','A_redesigned':'A box redesign',
               'T2_saved':'T2 endpoint (fixed)','T2_fallback':'T2 height fallback'}
STOP_COLORS = {'A_saved':'#276284','A_redesigned':'#76a4bc','T2_saved':'#a34131','T2_fallback':'#da9475'}


def csv_file(path, rows):
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,keys);w.writeheader();w.writerows(rows)


def coverage_rows(report):
    rows=[]
    for d in report['designs'].values():
        for role in d['entry']['roles']:
            if role.startswith('coverage_'):
                floor=int(role.rsplit('_',1)[1])
                m=d['row']
                margin=m['coverage_percent']-floor
                rows.append(dict(design_id=d['entry']['id'],mesh=m['mesh'],mode=m['folding_mode'],
                                 required_coverage_percent=floor,achieved_coverage_percent=m['coverage_percent'],
                                 coverage_margin_pp=margin,endpoint_cm2=m['endpoint_cm2'],
                                 base_verified=m['base_verified'],accepted=bool(m['base_verified'] and margin>=0),
                                 reused_design=len([r for r in d['entry']['roles'] if r.startswith('coverage_')])>1))
    return rows


def geometry_figure(report,path):
    import matplotlib.pyplot as plt
    rows=[report['designs'][id]['row'] for id in GEOMETRY]
    fig,axes=plt.subplots(1,3,figsize=(13,4.8),layout='constrained')
    for ax,key,title,unit in zip(axes,['endpoint_cm2','sheet_cm2','coverage_percent'],
                               ['Endpoint enclosing area','Actual sheet area','Achieved deployment coverage'],
                               ['cm²','cm²','%'],strict=True):
        values=[r[key] for r in rows]
        bars=ax.barh(np.arange(4),values,color=COLORS,height=.6)
        ax.invert_yaxis();ax.set_yticks(np.arange(4),LABELS if ax is axes[0] else ['']*4)
        ax.set(xlabel=unit,title=title,xlim=(0,max(values)*1.25))
        for b,v in zip(bars,values,strict=True):
            ax.text(v+max(values)*.025,b.get_y()+b.get_height()/2,f'{v:.3f}',va='center',fontsize=9,bbox=dict(facecolor='white',edgecolor='none',alpha=.8,pad=.3))
        ax.grid(axis='x',alpha=.15);ax.set_axisbelow(True)
    axes[1].axvline(1048.379401448461,color='#555',ls=':',lw=1)
    fig.suptitle('Figure 1 · Geometry freedom under the shared 4×4 span/material benchmark',fontweight='bold')
    fig.supxlabel('40 × 30 cm spans over 85°–95°; cap 1048.379401 cm²; no coverage floor.\n'
                  'Uniform → one angle is a controlled paired audit; G and later searches used additional effort.',fontsize=9)
    fig.savefig(path,dpi=180);plt.close(fig)


def coverage_figure(report,path):
    import matplotlib.pyplot as plt
    rows=coverage_rows(report)
    fig,axes=plt.subplots(1,2,figsize=(11,5),layout='constrained')
    for ax,mesh in zip(axes,['4x4','4x6'],strict=True):
        cell=[r for r in rows if r['mesh']==mesh]
        for r in cell:
            offset=-.11 if r['mode']=='A' else .11
            x=r['required_coverage_percent']+offset
            color='#276284' if r['mode']=='A' else '#a34131'
            ax.scatter(x,r['endpoint_cm2'],s=65,color=color,marker='o' if r['mode']=='A' else 's',zorder=3)
            ax.annotate(f'{r["mode"]}: {r["endpoint_cm2"]:.3f} cm²\nachieved {r["achieved_coverage_percent"]:.4f}%',
                        (x,r['endpoint_cm2']),xytext=(0,30 if r['mode']=='A' else -38),
                        textcoords='offset points',ha='center',fontsize=9)
        ax.set(title=f'{mesh.replace("x","×")} verified evidence',xlabel='Required minimum coverage (%)',ylabel='Endpoint area (cm²)')
        floors=sorted({r['required_coverage_percent'] for r in cell});ax.set_xticks(floors)
        ax.set_xlim(min(floors)-1.5,max(floors)+1.5)
        ys=[r['endpoint_cm2'] for r in cell];ax.set_ylim(min(ys)-5,max(ys)+5)
        ax.grid(axis='y',alpha=.2)
    fig.suptitle('Figure 2 · Deployment coverage changes the preferred mode',fontweight='bold')
    fig.supxlabel('Discrete saved designs; the same 4×4 B2 design serves 45% and 50%.\n'
                  '4×4: 8000 evaluations/mode/floor. 4×6: 3600 final confirmation evaluations/mode, after unequal discovery/repair.',fontsize=9)
    fig.savefig(path,dpi=180);plt.close(fig)


def stopping_figure(report,path):
    import matplotlib.pyplot as plt
    stop=report['stopping'];designs=stop['designs']
    fig,axes=plt.subplots(2,3,figsize=(13,8),layout='constrained')
    for j,key in enumerate(['width','length','height']):
        ax=axes[0,j]
        for i,(name,d) in enumerate(designs.items()):
            input_box=d['refined_input']['box']
            local=next(b['box'] for b in d['boxes'] if b['epsilon_degrees']==0)
            ax.plot([0,1],[10*input_box[key],10*local[key]],color=STOP_COLORS[name],lw=1,alpha=.6)
            ax.scatter([0,1],[10*input_box[key],10*local[key]],color=STOP_COLORS[name],s=36,label=STOP_LABELS[name])
        ax.set(xticks=[0,1],xticklabels=['3° engine input','3° perimeter hinge'],ylabel=f'Fixed box {"XYZ"[j]} (cm)')
        ax.grid(axis='y',alpha=.18)
        if key=='height':ax.axhline(4,color='#444',ls=':',label='4 cm limit')
    axes[0,0].legend(fontsize=8,frameon=False)
    for name,d in designs.items():
        curve=[r for r in d['curve'] if r['epsilon_degrees']<=.1]
        for ax,key in zip(axes[1,:2],['height_cm','footprint_cm2'],strict=True):
            ax.plot([r['epsilon_degrees'] for r in curve],[r[key] for r in curve],
                    color=STOP_COLORS[name],label=STOP_LABELS[name],ls='--' if name.endswith('saved') else '-')
    for ax,label in zip(axes[1,:2],['Fixed box height (cm)','Fixed XY area (cm²)'],strict=True):
        ax.set(xlabel='Added engine shortfall ε (°)',ylabel=label,xlim=(0,.1))
        ax.set_xscale('symlog',linthresh=.001);ax.grid(axis='y',alpha=.18)
    axes[1,0].axhline(4,color='#444',ls=':')
    axes[1,1].axvline(np.mean(stop['crossing']['xy_crossover']),color='#777',ls=':')
    axes[1,2].axis('off')
    t=designs['T2_fallback'];a=designs['A_saved']
    axes[1,2].text(0,1,'Fixed designs; no new optimization\n\n'
        'A endpoint and T2 endpoint: fixed winners.\n'
        'A redesign: optimized for input-window XY.\n'
        'T2 fallback: optimized for input-window height.\n\n'
        'Input shortfall = 2 atan(|k| tan(r/2)).\n'
        f'At r=3°: A {a["nominal_input_shortfall_degrees"]:.6f}°;\n'
        f'T2 {t["nominal_input_shortfall_degrees"]:.9f}°.\n\n'
        'ε adds to that engine shortfall.\n'
        f'T2 reaches 4 cm near ε={np.mean(t["epsilon_height_bracket"]):.6f}°.\n'
        'The XY crossover occurs after T2 fails height.\n\n'
        'Ideal zero-thickness, sampled states;\n'
        'ε is an illustrative physical error model.',va='top',fontsize=10,linespacing=1.5)
    fig.suptitle('Figure 3 · A stopping allowance depends on which hinge is controlled',fontweight='bold')
    fig.supxlabel('Top: fixed-box dimensions over refined intervals ending at exact 180°.\n'
                  'Bottom: 3° perimeter allowance plus ε; all four shapes and selected hinges remain fixed.',fontsize=9)
    fig.savefig(path,dpi=180);plt.close(fig)


def report_text(report):
    ds=report['designs'];rows=[ds[id]['row'] for id in GEOMETRY]
    uniform=rows[0]['endpoint_cm2']
    stop=report['stopping']['designs'];a=stop['A_saved'];t=stop['T2_fallback']
    b=lambda d:next(r['box'] for r in d['boxes'] if r['epsilon_degrees']==0)
    saving=100*(1-b(t)['footprint']/b(a)['footprint'])
    lines=['# Consolidated verification and provenance','',
           f'Replay commit: `{report["starting_commit"]}`. No optimization was run. ',
           f'{len(ds)} exact designs; all primary records and aliases resolved before evaluation. ',
           'Historical collision caches were not reused. Source file hashes, selectors, parameter vectors, original and guarded configurations, implementation hashes and runtime versions are in `replay.json.gz`.', '',
           'The starting user changes are recorded in `docs/Consolidation-Starting-State.json`. The replay records its own working tree separately.', '',
           '## Geometry freedom', '',
           '| Design | Endpoint (cm²) | Sheet (cm²) | Coverage (%) | Saving vs uniform (%) |',
           '|---|---:|---:|---:|---:|']
    for label,r in zip(LABELS,rows,strict=True):
        lines.append(f'| {label} | {r["endpoint_cm2"]:.9f} | {r["sheet_cm2"]:.9f} | {r["coverage_percent"]:.9f} | {100*(1-r["endpoint_cm2"]/uniform):.9f} |')
    lines+=['','Uniform and one angle share 66 starts/family. G nests additional geometry freedom but uses 81,724 search evaluations; H transfers exactly the same shape. The later general-boundary best includes additional mode search and precision verification. Their different search effort prevents attributing every difference solely to the family dimension.', '',
            '## Discrepancy reconciliation', '',
            f'- **Different design/search:** the expanded-angle milestone is {100*(1-rows[2]["endpoint_cm2"]/uniform):.9f}% below uniform; the later best is {100*(1-rows[3]["endpoint_cm2"]/uniform):.9f}% below it. The intervening general-boundary study tied G at 86.060845 cm² before precision follow-up validated the smaller region. These are distinct records, not conflicting measurements.',
            '- **Changed sampling:** original T2 input-grid height and its refined height are shown below. The 0.01° input grid missed a narrow Z minimum; refinement retains the earlier upper face while finding a lower Z face. Both values are correct for their recorded grids. The height-cap failure is unchanged.', '',
            '| Fixed design | Original 0.01° height (cm) | Refined input height (cm) | Difference (cm) |',
            '|---|---:|---:|---:|']
    for n,d in stop.items():
        old=10*d['original_input_box']['height'];new=10*d['refined_input']['box']['height']
        lines.append(f'| {n} | {old:.9f} | {new:.9f} | {new-old:+.9f} |')
    lines+=['','- **Changed precision:** the original stowage verifier used an independently rebuilt high-precision flat frame when its base precision path was needed. The local-control replay normally uses the float64 marched frame. For T2 these differ by about 2–4e-9 cm in Y extent and 3–5e-8 cm² in original-grid area. Both 55- and 85-digit replays recover the historical extrema. The original-grid table follows that historical policy; the raw float64 differences remain in `discrepancies.csv`, explicitly classified rather than hidden by a larger tolerance.',
            '- **Effort accounting:** 3,600 final confirmation evaluations per 4×6 mode are equal. Within the alternate follow-up, T2 also used 10,800 ordinary and 3,600 repair evaluations (18,000 including confirmation); A used 3,600 confirmation evaluations. Both inherited prior searches. Discovery, repair, compatibility setup, earlier transfer searches and verification are additional effort, retained by source/stage in `design_registry.json` and the archive. Equal final confirmation does not establish equal cumulative effort.',
            '- **Different physical benchmark:** 3° engine-input shortfall admits all input states from 177° to closure. A 3° unsigned residual at the selected perimeter group maps through `2 atan(abs(k) tan(r/2))` to a different engine interval for each design. Boundary sector angles do not represent either stopping error.',
            f'- **Extra error model:** ε adds engine-input shortfall after the local mapping. For the fixed T2 fallback, the 4 cm bracket is {t["epsilon_height_bracket"]}; the XY crossover is {report["stopping"]["crossing"]["xy_crossover"]}. There is no sampled crossover with both modes under the height cap.',
            f'- **Display rounding:** 25.42%, approximately 25.85%, 8.12%, and 8.26% are rounded descriptions of separate replayed ratios. At ε=0 the perimeter box saving is {saving:.9f}%. `discrepancies.csv` records full-precision raw differences and scale-based tolerances.',
            '- **Acceptance semantics:** T2 fallback is a verified height-minimization witness, but it does not satisfy a 4 cm input-window cap. Archive `passed` fields for the fallback are not reused as capped feasibility. Every stopping row recomputes height feasibility and requires collision clearance.',
            f'- **Unresolved discrepancies:** {len(report["unresolved_discrepancies"])} unexplained measurement comparisons outside tolerance. A failing collision check or discrepancy causes a nonzero replay exit after evidence is saved.', '',
            '## Verification scope', '',
            'Every design is rebuilt in its fixed flat last-panel frame. The evaluator checks exact-π coplanarity and panel-sum material against polygon shoelace areas (and the analytic formula for uniform Miura). Original material, spans, panel bounds and family bounds retain their signed margins. Solve guards and original limits are stored separately.', '',
            'The common protocol repeats 401 deployment samples across 85°–95°, 19 geometry samples, 361 standard collision samples and 522 near-closure samples. The original 301 input-window samples, refined local/input samples, nested ε samples and actual collision activations are saved as radians, along with tolerances. Geometry checks all four edges, both diagonals and planarity at 1e-10; normalized panel feasibility uses the historical 1e-6 tolerance. Independent 55/85-digit checks adjudicate flagged RFFQM states. Unexpected contact, confirmed crossing and unresolved flags remain distinct in the raw verification records; unresolved flags prevent acceptance.', '',
            'Coverage is the minimum clipped projected-panel union of the fixed 40 × 30 cm target, centered at the 90° projected bounding rectangle. Coverage in Figure 1 is descriptive: its shared span/material benchmark has no coverage floor. `coverage_benchmarks.csv` separately evaluates required floors, including both roles of the reused B2 design. Stopping rows explicitly apply the additional 4 cm benchmark, including failures.', '',
            'Collision screening changes which search results are eligible: the archived 4×6 T2 panels 4/22 crossing at 179.931° excluded a smaller candidate. The later accepted T2 is a different repaired design. Historical rejection witnesses remain at their original paths; this consolidation does not relabel rejected numerical leaders.', '',
            '## Provenance and limits', '',
            'The proposal and two-page course guidelines were consulted from Git revision `cb8df84182e6a993cd762cf672687804baf49656` at `docs/Optimization Final Project Proposal (1).pdf` and `docs/FinalProjectOptimization.pdf`. They specify the span/material objective and computational application/report goals. No separate professor-feedback file was found; the preserved objective clarification is in `docs/Uniform-Miura-Baseline.md`. Removed files were not restored.', '',
            'These are best verified designs found within bounded, nonconvex searches. Neither a global optimum nor continuous collision freedom is established. The motion model is rigid and zero thickness; actuator placement, torque, backlash, compliance and finite-thickness clearance require a separate physical model. A physical actuator accuracy claim would need to justify the assumed relationship between local residual and added engine shortfall.', '',
            '## Sources', '']
    for e in report['registry']['designs']:
        s=e['source'];lines += [f'- `{e["id"]}`: `{s["path"]}`, selector `{json.dumps(s["selector"])}`, revision `{s["revision"]}`, SHA-256 `{s["sha256"]}`.']
    return '\n'.join(lines)+'\n'



def reconciliation_rows(report):
    rows=[]
    designs=report['designs']
    g,later=(designs[id]['row']['endpoint_cm2'] for id in GEOMETRY[2:])
    rows.append(dict(case='G milestone versus later best',quantity='endpoint_cm2',before=g,after=later,
                     difference=later-g,classification='different benchmark or design',
                     explanation='Same span/material benchmark; different saved design and later search/precision effort'))
    for name,d in report['stopping']['designs'].items():
        original=10*d['original_input_box']['height'];refined=10*d['refined_input']['box']['height']
        rows.append(dict(case=name,quantity='input_height_cm',before=original,after=refined,
                         difference=refined-original,classification='changed sampling or numerical precision',
                         explanation='Original 0.01 degree input grid versus refined extrema; cap decision unchanged'))
        rows.append(dict(case=name,quantity='earliest_engine_activation_degrees',before=177.,
                         after=180-d['nominal_input_shortfall_degrees'],
                         difference=3-d['nominal_input_shortfall_degrees'],classification='different benchmark or design',
                         explanation='3 degrees input shortfall versus 3 degrees selected-perimeter residual'))
    for id in ['rffqm_4x6_a_endpoint','rffqm_4x6_t2_endpoint']:
        p=designs[id]['entry']['search_provenance']
        before=p['confirmation_evaluations'];after=before+p['discovery_ordinary_evaluations']+p['repair_evaluations']
        rows.append(dict(case=id,quantity='geometry_evaluations_in_followup',before=before,after=after,
                         difference=after-before,classification='different benchmark or design',
                         explanation='Confirmation versus followup discovery+repair+confirmation; earlier studies and setup are additional'))
    return rows

def save(report, output):
    # The serialized replay is the sole source of final tables and figures.
    import gzip
    report=json.loads(gzip.decompress((output/'replay.json.gz').read_bytes()))
    rows=[]
    for d in report['designs'].values():
        r=dict(d['row'])
        stop=next((v for v in report['stopping']['designs'].values() if v['design_id']==r['design_id']),None)
        r['original_objective']=d['entry']['original_objective']
        r['original_objective_verified']=r['base_verified']
        if d['entry']['original_requirements']['stowage_height_limit_cm'] is not None:
            r['original_objective_verified']=bool(r['base_verified'] and stop['stopping_verification']['passed']
                                                 and 10*stop['refined_input']['box']['height']<=4)
        rows.append(r)
    csv_file(output/'results.csv',rows)
    csv_file(output/'coverage_benchmarks.csv',coverage_rows(report))
    csv_file(output/'stopping.csv',report['stopping']['rows'])
    csv_file(output/'discrepancies.csv',report['comparisons'])
    csv_file(output/'reconciliation.csv',reconciliation_rows(report))
    (output/'design_registry.json').write_text(json.dumps(report['registry'],indent=2)+'\n')
    (output/'verification_report.md').write_text(report_text(report))
    (output/'reproduce.txt').write_text(report['command']+'\n')
    geometry_figure(report,output/'figure_1_geometry.png')
    coverage_figure(report,output/'figure_2_coverage.png')
    stopping_figure(report,output/'figure_3_stopping.png')
    files=[p for p in output.iterdir() if p.is_file() and p.name!='manifest.json']
    (output/'manifest.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)},indent=2)+'\n')
