"""English local Shiny interface for the ordinvrisk package."""
import asyncio
import importlib.util
import json
import math
import os
from pathlib import Path
import sys
import threading
import time
from uuid import uuid4
import pandas as pd
from shiny import App, reactive, render, ui

PACKAGE = Path(__file__).resolve().parent/'ordinvrisk'
spec = importlib.util.spec_from_file_location('_ordinvrisk_science', PACKAGE/'__init__.py', submodule_search_locations=[str(PACKAGE)])
science = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = science
spec.loader.exec_module(science)
validate_params, evaluate, tolerable_D, fit_m1, risk_interval_delta, mc_check = [getattr(science, k) for k in ['validate_params','evaluate','tolerable_D','fit_m1','risk_interval_delta','mc_check']]
DEFAULT={'lambda':[.6]*5,'tau':[[-1.8,-.9,-.2,.5,1.3]]*5,
         'theta_r':[1.]*5,'theta_f':[.5,.7,.9,1.2,1.5],'alpha':0.}
ROOT=Path(os.environ.get('ORDINVRISK_ROOT',Path(__file__).resolve().parents[1]))
AUDIT=Path(os.environ.get('ORDINVRISK_AUDIT',ROOT/'.ordinvrisk/submissions'))
LOCK=threading.Lock()
FALLBACK='The calculation could not be completed with these inputs. Please check the values and try again.'
WEB_PSI_ERROR='The web application supports only psi = 1; use the Python or R package for psi != 1.'
GROUP_D_U_NOTE='Loadings or thresholds differ between groups; D_u is not reported.'
MESSAGES={
 WEB_PSI_ERROR:WEB_PSI_ERROR,
 'The latent distribution must be normal.':'The latent distribution must be normal.',
 'psi must be a finite positive scalar.':'psi must be a finite positive scalar.',
 'The sum-score variance is zero or not finite; risk is undefined.':'The sum-score variance is zero or not finite; risk is undefined.',
 'Available':'Available', 'Unavailable':'Unavailable', 'Estimation failed':'Estimation failed',
 'Parameters must be a JSON object.':'Parameters must be a JSON object.',
 'Only the probit link is supported.':'Only the probit link is supported.',
 'The latent distribution must be normal with variance one.':'The latent distribution must be normal with variance one.',
 'Parameter dimensions do not match the item and response counts.':'Parameter dimensions do not match the item and response counts.',
 'There must be at least two response options (C).':'There must be at least two response options.',
 'The response count does not match the thresholds.':'The response count does not match the thresholds.',
 'All parameter values must be finite.':'All parameter values must be finite.',
 'Each loading (lambda) must be greater than zero.':'Each loading must be greater than zero.',
 'Each residual variance (theta_r and theta_f) must be greater than zero.':'Each residual variance must be greater than zero.',
 'Thresholds must be strictly increasing within each item.':'Thresholds must be strictly increasing within each item.',
 'Focal lambda_f must be a numeric array with reference dimensions.':'Focal lambda_f must be a numeric array with reference dimensions.',
 'Focal tau_f must be a numeric array with reference dimensions.':'Focal tau_f must be a numeric array with reference dimensions.',
 'Focal lambda_f values must be finite.':'Focal lambda_f values must be finite.',
 'Focal tau_f values must be finite.':'Focal tau_f values must be finite.',
 'Focal loadings (lambda_f) must be greater than zero.':'Focal loadings (lambda_f) must be greater than zero.',
 'Focal thresholds (tau_f) must be strictly increasing within each item.':'Focal thresholds (tau_f) must be strictly increasing within each item.',
 'n_r must be a finite integer of at least two.':'Reference group size must be a finite integer of at least two.',
 'n_f must be a finite integer of at least two.':'Focal group size must be a finite integer of at least two.',
 'The number of Monte Carlo repeats must be a positive integer.':'The number of Monte Carlo repeats must be a positive integer.',
 'Data fitting is validated only for five items, six response options and two groups.':'Data fitting is validated only for five items, six response options and two groups.',
 'Select five different item columns, excluding the group column.':'Select five different item columns, excluding the group column.',
 'The group column must not contain missing values.':'The group column must not contain missing values.',
 'The group column must identify exactly two groups.':'The group column must identify exactly two groups.',
 'The reference group is absent from the group column.':'The reference group is absent from the group column.',
 'Item responses must be integers.':'Item responses must be integers.',
 'Item responses must be finite.':'Item responses must be finite.',
 'Item responses must be between one and the response count (1..C).':'Item responses must be between one and the response count.',
 'The scoring dictionary is missing an item or the Keying column.':'The scoring dictionary is missing an item or the Keying column.',
 'Dictionary Keying values must be -1 or 1.':'Dictionary Keying values must be -1 or 1.',
 'Reverse-scored items must also be selected as item columns.':'Reverse-scored items must also be selected as item columns.',
 'A group has fewer than two people after removing incomplete responses.':'A group has fewer than two people after removing incomplete responses.',
 'The calculation reached its time limit.':'The calculation reached its time limit.',
 'The fit did not meet the required convergence or curvature checks.':'The fit did not meet the required convergence or curvature checks.',
 'Estimation failed; risk and intervals are unavailable.':'Estimation failed; risk and intervals are unavailable.',
 'Estimation failed the convergence or curvature checks.':'Estimation failed the convergence or curvature checks.',
 'The information matrix is nearly singular; the interval is unavailable.':'The information matrix is nearly singular; the interval is unavailable.',
}
LIMITS=[
 'Use only a probit link, normal latent distributions, local independence and two groups. Risks assume equal latent means and unit latent variances (α<sub>f</sub> = 0, ψ<sub>f</sub> = 1).',
 'The sealed grid used response counts (C) in {2,3,5,7}, item counts (J) in {5,10,20}, loadings (λ) of .6 or equally spaced .4–.8, reference residual variances (θ<sub>r</sub>) in {.64,1}, residual variance ratios in {.25,.5,1.5625,2.25,4} on the first p in {1,round(.3J),J} items, threshold shifts in {0,.5,1,-1}, reference sizes (n<sub>r</sub>) in {30,100,300,1000}, and size ratios (n<sub>f</sub>/n<sub>r</sub>) in {.5,1}.',
 'The built-in fitter (fit_m1) was validated only for five items and six response options (J = 5, C = 6).',
 'Being able to calculate a design outside the checked grid does not mean it has been validated.',
 'For small, unequal groups, use the corrected approximation and consider a Monte Carlo check.',
 'Model misspecification can change risk. This tool cannot diagnose or remove that risk.',
 'Plug-in point estimates ignore uncertainty in the estimated parameters.',
 'Delta intervals reflect only the uncertainty of the fitted parameters. They exclude approximation error and model misspecification and are not direct intervals for the true rejection probability.',
 'The parametric bootstrap reported in the manuscript is not used in this tool.',
]
METRICS={
 'D_s':('Signed score impact (D<sub>s</sub>)','A signed standardized summary of group differences in expected item scores, arising from unequal loadings, thresholds or residual variances; positive and negative item effects can cancel.'),
 'D_u':('Unsigned score impact (D<sub>u</sub>)','An unsigned summary of item response differences; it does not have the calibration interpretation of the signed summary.'),
 'K':('Calibrated risk (K)','A calibration approximation based on the signed score impact and group sizes; it ignores differences in item noise patterns, skewness and item structure.'),
 'original':('Original approximate risk (original)','The original model-based approximate rejection probability for a two-sided Welch test at 5%, assuming equal latent means.'),
 'corrected':('Corrected approximate risk (corrected)','The corrected model-based approximate rejection probability for a two-sided Welch test at 5%, assuming equal latent means.'),
 'D_tol':('Tolerable signed impact (D<sub>tol</sub>)','The largest |D<sub>s</sub>| at which the calibrated risk K stays at or below 10% for these group sizes (K ignores differences in item noise patterns, skewness and item structure).'),
}
GLOSSARY={
 'Loading':'How strongly an item reflects the latent trait.',
 'Threshold':'A cut point on the underlying continuous item response separating adjacent response options.',
 'Residual variance':'The variance in the underlying item response that is unrelated to the trait, in absolute variance units.',
 'Reference and focal groups':'The two groups being compared; reference defines the baseline and focal is the other group.',
 'Welch t test':'A test comparing two observed score means that allows unequal variances.',
 'Monte Carlo check':'Repeated simulated samples under equal latent means; the fraction of significant tests checks the approximate risk numerically.',
 'Delta interval':'An interval for an approximation based on the estimation uncertainty of the fitted parameters, excluding approximation error and model misspecification.',
}
NOISE="how much of the item's response is unrelated to the trait in this group; equal values in the two groups mean no difference in item noise; a larger value means noisier responses in that group"
COLUMNS=[('lambda','Loading (λ)','how strongly this item reflects the trait (typical values 0.4–0.8)'),('tau','Thresholds (τ)','Cut points separating adjacent response options; enter C - 1 strictly increasing numbers separated by commas.'),('theta_r','Residual variance, reference group (θ<sub>r</sub>)',NOISE),('theta_f','Residual variance, focal group (θ<sub>f</sub>)',NOISE)]

def atomic(path, value):
    path.parent.mkdir(parents=True,exist_ok=True)
    with LOCK:
        tmp=path.with_name(path.name+'.'+uuid4().hex+'.tmp')
        tmp.write_text(json.dumps(value,ensure_ascii=False,indent=2),encoding='utf-8')
        retries=0
        for attempt in range(6):
            try: os.replace(tmp,path); break
            except PermissionError:
                retries+=1
                if attempt==5: raise
                time.sleep(.05*2**attempt)
        if retries:
            with (AUDIT/'atomic_retries.jsonl').open('a',encoding='utf-8') as log:
                log.write(json.dumps(dict(path=str(path),retries=retries))+'\n')

def english(message):
    raw=str(message)
    translated=MESSAGES.get(raw)
    if translated is None:
        # Dynamic package messages must never echo untrusted column names or raw text.
        if raw.startswith('CSV missing required columns: '): translated='The CSV is missing a required item or group column.'
        elif raw.startswith('Missing parameter or invalid parameter dimensions: '): translated='A required parameter is missing or has the wrong dimensions.'
    with LOCK:
        AUDIT.mkdir(parents=True,exist_ok=True)
        with (AUDIT/'messages.jsonl').open('a',encoding='utf-8') as log:
            log.write(json.dumps(dict(original=raw,english=translated or FALLBACK,mapped=translated is not None),ensure_ascii=False)+'\n')
        if translated is None:
            with (ROOT/'.ordinvrisk/untranslated_messages.log').open('a',encoding='utf-8') as log: log.write(raw+'\n')
    return translated or FALLBACK

def thresholds(categories,pattern):
    shift={'symmetric':0.,'higher':-.5,'lower':.5}[pattern]
    return [round(3.6*(k/categories-.5)+shift,12) for k in range(1,categories)]

def dimensions(j,c):
    if j is None or not math.isfinite(j) or int(j)!=j or not 1<=j<=40:
        raise ValueError('Number of items must be an integer from 1 to 40.')
    if c is None or not math.isfinite(c) or int(c)!=c or not 2<=c<=10:
        raise ValueError('Response options per item must be an integer from 2 to 10.')
    return int(j),int(c)

def control(widget,label,help_text):
    # Explicit units make independent/group and table-column label checks auditable.
    return ui.div(widget,ui.p(help_text,class_='help-text'),**{'data-control':'unit','data-label':label})

def numeric(name,label,value,help_text,display_label=None,**kwargs):
    return control(ui.input_numeric(name,label if display_label is None else display_label,value,**kwargs),label,help_text)

def button(name,label,help_text,**kwargs):
    return control(ui.input_action_button(name,label,**kwargs),label,help_text)

CSS='''
:root {--ink:#183239;--muted:#49636b;--edge:#b9c9cc;--surface:#f1f6f5;}
body {color:var(--ink);background:#fff;font-family:system-ui,sans-serif;}
main {max-width:1152px;margin:auto;padding:1.5rem;overflow-wrap:anywhere;}
h1 {font-size:1.8rem;} h2 {font-size:1.25rem;margin-top:1.5rem;}
p {line-height:1.6;} .help-text {color:var(--muted);margin:.25rem 0 1rem;}
.limits {border-left:4px solid #326c65;background:var(--surface);padding:1rem;}
.workspace {display:grid;grid-template-columns:minmax(240px,400px) minmax(0,1fr);gap:2rem;margin-top:1.5rem;}
.workspace > section {min-width:0;}
.shiny-input-container {width:100%!important;min-width:0;max-width:100%;}
input,select,textarea {max-width:100%;} button {white-space:normal!important;}
.error {border:2px solid #9c3029;padding:1rem;color:#7b201c;}
table {width:100%;border-collapse:collapse;} th,td {padding:.5rem;border-bottom:1px solid var(--edge);text-align:left;vertical-align:top;}
.table-scroll {overflow-x:auto;max-width:100%;} .item-table {min-width:900px;}
.item-table th {min-width:180px;} .item-table th:first-child {min-width:60px;}
.item-table input {width:100%;min-width:140px;} svg {width:100%;height:auto;}
input:focus,textarea:focus,button:focus,select:focus,summary:focus {outline:3px solid #326c65;outline-offset:2px;}
details {margin:1rem 0;} summary {font-weight:600;cursor:pointer;}
@media(max-width:767px) {.workspace{grid-template-columns:minmax(0,1fr);gap:1rem;}main{padding:1rem;}}
@media (min-width:768px){main{overflow-wrap:break-word;}}
'''
app_ui=ui.page_fluid(
 ui.tags.head(ui.tags.style(CSS)),
 ui.tags.main(
  ui.h1('Ordinal scale total-score risk'),
  ui.h2('What this tool does'),ui.p('Estimate how differences in item loadings, thresholds or residual variances may affect a comparison of total scores between groups with equal latent means.'),
  ui.h2('When not to use it'),ui.p('Do not use this as a test of a real group mean difference or as a check that your measurement model is correct. Use it only when the assumptions below are appropriate.'),
  ui.tags.details(ui.tags.summary('How to use this tool'),
   ui.tags.ol(ui.tags.li('Describe your scale: choose the number of items and response options, then enter item properties or load a file.'),ui.tags.li('Enter group sizes: enter the number of people in each group; data-file mode counts complete cases for you.'),ui.tags.li('Read the result: click Calculate, read the corrected approximate risk and limitations, and consider a Monte Carlo check.')),
   ui.p('A parameter file can set focal loadings (lambda_f) and thresholds (tau_f). Omitted values use the corresponding reference-group values. The web calculation uses psi = 1. Preset warnings flag loading ratios outside [0.7, 1.3] or absolute threshold differences above 0.4 reference item standard deviations.'),
   button('load_example','Load example','Load an artificial five-item, six-option example with 100 reference and 50 focal people. Then click Calculate.')),
  ui.tags.details(ui.tags.summary('Assumptions and limitations'),ui.tags.aside(*[ui.p(ui.HTML(t),**{'data-limit':f'L{i}'}) for i,t in enumerate(LIMITS,1)],id='limits',class_='limits')),
  ui.div(
   ui.tags.section(ui.h2('Describe your scale'),
    control(ui.input_select('mode','Input method',{'manual':'Manual entry','json':'Parameter file','csv':'Data file'}),'Input method','Choose manual entry for known item properties, a JSON parameter file, or a CSV of individual responses.'),
    ui.panel_conditional("input.mode === 'manual'",
     ui.p('Manual entry: first set the item and response counts. Choose a response pattern or edit each item directly. Residual variances are absolute values, not ratios.'),
     numeric('item_count','Number of items (J)',5,'Count the items whose scores will be added.',step=1),
     numeric('option_count','Response options per item (C)',6,'A 6-point scale from 1 = strongly disagree to 6 = strongly agree has C = 6.',step=1),
     control(ui.input_select('pattern','Response pattern',{'symmetric':'Symmetric','higher':'Shifted toward higher responses','lower':'Shifted toward lower responses','manual':'Edit manually'},selected='manual'),'Response pattern','Generate common cut points, or choose Edit manually to enter your own thresholds.'),
     ui.output_ui('item_fields')),
    ui.panel_conditional("input.mode === 'json'",
     ui.p('Parameter file: upload a JSON object with lambda, tau, theta_r, theta_f and optional lambda_f, tau_f and alpha. A params wrapper can also supply n_r and n_f, overriding the group-size fields.'),
     control(ui.input_file('params_file','Parameter file (JSON)',accept=['.json'],button_label='Browse',placeholder='No file selected'),'Parameter file (JSON)','Choose a JSON parameter file in the existing input format.')),
    ui.panel_conditional("input.mode === 'csv'",
     ui.p('Data file: use one row per person, five item columns scored 1 through 6, and a column identifying exactly two groups. Select the reference group. Mark reverse-scored items or upload a scoring dictionary; either method reverses an item once using C + 1 - x. Incomplete item rows are removed within this scale.'),
     control(ui.input_file('data_file','Response data (CSV)',accept=['.csv'],button_label='Browse',placeholder='No file selected'),'Response data (CSV)','Upload individual item responses and a two-group identifier column.'),
     ui.output_ui('csv_fields'),
     control(ui.input_file('key_file','Optional scoring dictionary (CSV)',accept=['.csv'],button_label='Browse',placeholder='No file selected'),'Optional scoring dictionary (CSV)','The first column contains item names; Keying must be -1 for reversed items or 1 otherwise.'),
     numeric('categories','Response options in data (C)',6,'Data fitting is validated only for five items with six response options.',step=1)),
    ui.panel_conditional("input.mode !== 'csv'",
     numeric('nr','Reference group size (n_r)',100,'Enter the number of people in the baseline group; at least two.',display_label=ui.HTML('Reference group size (n<sub>r</sub>)'),step=1),
     numeric('nf','Focal group size (n_f)',50,'Enter the number of people in the other group; at least two.',display_label=ui.HTML('Focal group size (n<sub>f</sub>)'),step=1)),
    button('calculate','Calculate','Calculate from parameters, or fit the two-group model to the selected data.',class_='btn-primary'),
    ui.hr(),ui.h2('Optional simulation check'),
    numeric('mc_R','Monte Carlo repeats (R)',1000,'More repeats reduce simulation uncertainty but take longer.',step=1),
    numeric('mc_seed','Simulation seed',20261167,'A nonnegative integer makes the simulation repeatable.',step=1),
    button('run_mc','Run Monte Carlo check','Simulate repeated samples for the last successful calculation.')),
   ui.tags.section(ui.h2('Results'),ui.output_ui('results'),ui.output_ui('mc_result'),
    ui.h2('Tolerable impact curve'),ui.p('The curve holds the current group-size ratio fixed and shows the signed impact boundary for a calibrated risk of 10%. It is not a separate Monte Carlo validation.'),ui.output_ui('curve')),
   class_='workspace'),
  ui.tags.details(ui.tags.summary('Glossary'),ui.tags.dl(*[ui.TagList(ui.tags.dt(k),ui.tags.dd(v)) for k,v in GLOSSARY.items()]))
 ),title='OrdInvRisk - total-score risk',lang='en')

def curve_svg(nr,nf,d_s):
    ns=[30,50,100,200,300,500,1000,2000]
    ticks=(30,100,300,1000,2000)
    values=[tolerable_D(n,max(2,round(n*nf/nr)),.10) for n in ns]
    log_min=math.log(min(ns[0],nr))
    log_span=math.log(max(ns[-1],nr))-log_min
    ymax=max(*values,abs(d_s))*1.1

    def x_coord(n):
        return 55+460*(math.log(n)-log_min)/log_span

    def y_coord(value):
        return 210-175*value/ymax

    points=' '.join(f'{x_coord(n):.4f},{y_coord(v):.4f}' for n,v in zip(ns,values))
    labels=''.join(
        f'<text class="curve-x-tick" x="{x_coord(n):.2f}" y="230" font-size="12" text-anchor="middle">{n}</text>'
        for n in ticks
    )
    point=f'<circle id="current-design-point" cx="{x_coord(nr):.4f}" cy="{y_coord(abs(d_s)):.4f}" r="5" fill="#9d4017"><title>Current design: n_r = {nr:.0f}, |D_s| = {abs(d_s):.6g}</title></circle>'
    svg=(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 560 270" role="img" aria-label="Tolerable signed impact at calibrated risk 10 percent and current design">'
         f'<path d="M55 25V210H525" fill="none" stroke="#49636b"/><polyline points="{points}" fill="none" stroke="#23685e" stroke-width="3"/>'
         f'{point}{labels}<text x="270" y="258" text-anchor="middle">Reference group size (log scale)</text>'
         '<text x="8" y="24">|D<tspan font-size="75%" dy="3">s</tspan><tspan dy="-3">|</tspan></text>'
         f'<text x="4" y="{y_coord(ymax):.4f}" dominant-baseline="middle" font-size="12">{ymax:.3g}</text><text x="30" y="{y_coord(0):.4f}" dominant-baseline="middle" font-size="12">0</text></svg>')
    return ui.TagList(ui.HTML(svg),ui.tags.details(ui.tags.summary('View curve values'),ui.div(ui.tags.table(ui.tags.thead(ui.tags.tr(*[ui.tags.th(ui.HTML(x)) for x in ['Reference group size (n<sub>r</sub>)','Focal group size (n<sub>f</sub>)','Tolerable impact (D<sub>tol</sub>)']])),ui.tags.tbody(*[ui.tags.tr(ui.tags.td(n),ui.tags.td(max(2,round(n*nf/nr))),ui.tags.td(f'{v:.6g}')) for n,v in zip(ns,values)])),class_='table-scroll')))

def interpretation(nr,nf,risk):
    return f'With {nr} people in the reference group and {nf} in the focal group: if the two groups had the same latent (true) mean, the model-based approximate probability that a two-sided Welch t test on the observed sum scores at the 5% level reports a significant difference is {risk*100:.3g}% (nominal: 5%).'

def server(input,output,session):
    state=reactive.Value(None); message=reactive.Value('Enter your inputs, then click Calculate.'); mc=reactive.Value(None)
    example=reactive.Value(False)

    @reactive.effect
    @reactive.event(input.load_example)
    def load_example():
        example.set(True)
        ui.update_select('mode',selected='manual'); ui.update_numeric('item_count',value=5); ui.update_numeric('option_count',value=6)
        ui.update_select('pattern',selected='manual'); ui.update_numeric('nr',value=100); ui.update_numeric('nf',value=50)
        for k in ['lambda','tau','theta_r','theta_f']:
            for i,v in enumerate(DEFAULT[k]):
                ui.update_text(f'{k}_{i}',value=', '.join(map(str,v)) if k=='tau' else str(v))

    @output(suspend_when_hidden=False)
    @render.ui
    def item_fields():
        try: j,c=dimensions(input.item_count(),input.option_count())
        except ValueError as exc: return ui.p('Error: '+str(exc),role='alert',id='dimension-error')
        pattern=input.pattern(); use_example=example()
        rows=[]
        for i in range(j):
            cells=[ui.tags.th(str(i+1),scope='row')]
            for k,_,_ in COLUMNS:
                if k=='tau': v=DEFAULT[k][i] if pattern=='manual' and j==5 and c==6 else thresholds(c,'symmetric' if pattern=='manual' else pattern)
                elif k=='lambda': v=.6
                elif k=='theta_r': v=1.
                else: v=DEFAULT[k][i] if use_example and j==5 and c==6 else 1.
                text=', '.join(map(str,v)) if k=='tau' else str(v)
                cells.append(ui.tags.td(ui.input_text(f'{k}_{i}',None,text),headers='col-'+k))
            rows.append(ui.tags.tr(*cells))
        heads=[ui.tags.th('Item')]+[ui.tags.th(ui.span(ui.HTML(label)),ui.p(help_text,class_='help-text'),id='col-'+k,**{'data-column':k}) for k,label,help_text in COLUMNS]
        return ui.div(ui.tags.table(ui.tags.thead(ui.tags.tr(*heads)),ui.tags.tbody(*rows),class_='item-table'),class_='table-scroll',tabindex='0',role='region',**{'aria-label':'Item properties table'})

    @reactive.calc
    def csv_data():
        if not input.data_file(): return None
        return pd.read_csv(input.data_file()[0]['datapath'])

    @render.ui
    def csv_fields():
        try: df=csv_data()
        except Exception as exc: return ui.div('Error: '+english(exc),role='alert')
        if df is None: return ui.p('Upload a CSV, then select item and group columns.')
        cols=list(df.columns)
        return ui.TagList(
         control(ui.input_checkbox_group('items','Item columns',cols),'Item columns','Select the five columns whose scores will be added.'),
         control(ui.input_select('group','Group column',{'':'Choose a group column',**{str(x):str(x) for x in cols}},selected='gender' if 'gender' in cols else ''),'Group column','Choose the column identifying exactly two groups.'),
         ui.output_ui('reference_field'),
         control(ui.input_checkbox_group('reverse','Reverse-scored items',cols),'Reverse-scored items','Select items to reverse using C + 1 - x. Do not also reverse the source CSV.'))

    @render.ui
    def reference_field():
        df=csv_data()
        if df is None or not input.group(): return ui.p('Choose a group column to select the reference group.')
        labels=[str(x) for x in pd.unique(df[input.group()].dropna())]
        return control(ui.input_select('reference','Reference group',labels,selected='1' if '1' in labels else labels[0] if labels else None),'Reference group','Choose the baseline group; the remaining group is the focal group.')

    @reactive.effect
    @reactive.event(input.calculate)
    async def calculate():
        state.set(None); mc.set(None); message.set('Calculating. Data fitting uses ten fixed starting points; please wait.')
        try:
            delta=None
            if input.mode()=='csv':
                df=csv_data()
                if df is None: raise ValueError('Upload a response data CSV first.')
                # Keep a missing group as a missing-column input to the package validator.
                group=input.group() or '__missing_group__'
                key=input.key_file()
                kwargs=dict(reference=input.reference() if input.group() else None,reverse=input.reverse() or [],keying=key[0]['datapath'] if key else None,categories=input.categories(),deadline=float(os.environ['ORDINVRISK_DEADLINE']) if 'ORDINVRISK_DEADLINE' in os.environ else None)
                fit=await asyncio.to_thread(fit_m1,df,list(input.items() or []),group,**kwargs)
                if fit['status']!='Available': raise RuntimeError(english(fit['status'])+': '+english(fit['reason']))
                params=fit['params']; nr=fit['nr']; nf=fit['nf']; values=fit['risk']
                delta=await asyncio.to_thread(risk_interval_delta,fit)
            else:
                nr=input.nr(); nf=input.nf()
                if input.mode()=='json':
                    if not input.params_file(): raise ValueError('Upload a parameter JSON file first.')
                    upload=input.params_file()[0]
                    if not upload['name'].lower().endswith('.json'): raise ValueError('Choose a file with a .json extension.')
                    try: payload=json.loads(Path(upload['datapath']).read_text(encoding='utf-8-sig'))
                    except (ValueError,UnicodeError): raise ValueError('The parameter file must contain valid JSON.')
                    if not isinstance(payload,dict): raise ValueError('The parameter file must contain a JSON object.')
                    params=payload.get('params',payload); nr=payload.get('n_r',nr); nf=payload.get('n_f',nf)
                else:
                    j,c=dimensions(input.item_count(),input.option_count())
                    params={k:[] for k in ['lambda','tau','theta_r','theta_f']}
                    for i in range(j):
                        for k in params:
                            try: value=[float(v.strip()) for v in input[f'{k}_{i}']().split(',')] if k=='tau' else float(input[f'{k}_{i}']())
                            except (ValueError,TypeError): raise ValueError('Enter numeric item values; separate thresholds with commas.')
                            if k=='tau' and len(value)!=c-1: raise ValueError('Each item needs exactly one fewer threshold than response options.')
                            params[k].append(value)
                    params['alpha']=0.
                params=validate_params(params)
                if input.mode()=='json' and params['psi']!=1:
                    raise ValueError(WEB_PSI_ERROR)
                atomic(AUDIT/f'submission-{uuid4().hex}.json',dict(mode=input.mode(),params=params,nr=nr,nf=nf))
                values=await asyncio.to_thread(evaluate,params,nr,nf)
            chart=await asyncio.to_thread(curve_svg,nr,nf,values['D_s'])
            state.set(dict(params=params,nr=int(nr),nf=int(nf),values=values,delta=delta,chart=chart))
            message.set('Calculation complete.')
        except Exception as exc:
            raw=str(exc)
            # Only our literal English UI errors may pass through directly.
            local={'Upload a response data CSV first.','Upload a parameter JSON file first.','Choose a file with a .json extension.','The parameter file must contain valid JSON.','The parameter file must contain a JSON object.','Enter numeric item values; separate thresholds with commas.','Each item needs exactly one fewer threshold than response options.','Number of items must be an integer from 1 to 40.','Response options per item must be an integer from 2 to 10.'}
            message.set('Error: '+(raw if raw in local else english(raw)))

    @render.ui
    def results():
        result=state()
        if result is None:
            msg=message()
            return ui.TagList(ui.div(msg,role='alert' if msg.startswith('Error:') else 'status',class_='error' if msg.startswith('Error:') else '',id='result-message'),ui.p('Unavailable until a calculation completes.',id='delta-status'))
        values=result['values']
        rows=[ui.tags.tr(ui.tags.th(ui.HTML(label),scope='row'),ui.tags.td('not reported' if values[k] is None else f"{values[k]:.6g}",id='metric-'+k),ui.tags.td(ui.HTML(meaning))) for k,(label,meaning) in METRICS.items()]
        warning=result['values']['diagnostics']['warning']
        rows.append(ui.tags.tr(ui.tags.th('Approximation check',scope='row'),
                                ui.tags.td(warning or 'Within the bounds of the validation grids (each dimension checked separately)',id='approximation-check',colspan=2)))
        delta=result['delta']
        if delta is None:
            rows.append(ui.tags.tr(ui.tags.th('Parameter uncertainty (delta interval)'),ui.tags.td('Unavailable: parameter files and manual entries have no observed information matrix.',id='delta-status')))
        elif delta['label']!='Available':
            rows.append(ui.tags.tr(ui.tags.th('Parameter uncertainty (delta interval)'),ui.tags.td('Unavailable: '+english(delta['reason']),id='delta-status')))
        else:
            rows.append(ui.tags.tr(ui.tags.th('Parameter uncertainty (delta interval)'),ui.tags.td('Available: 95% intervals for fitted-parameter uncertainty only.',id='delta-status')))
            for k in ['D_s','D_u','K','original','corrected']:
                lo,hi=delta['outputs'][k]['interval']
                rows.append(ui.tags.tr(ui.tags.th(ui.HTML('Parameter uncertainty for '+METRICS[k][0]+' (95% delta interval)')),ui.tags.td(f'[{lo:.6g}, {hi:.6g}]',id='delta-'+k),ui.tags.td(GLOSSARY['Delta interval'])))
        note=ui.p(GROUP_D_U_NOTE,id='group-d-u-note') if values.get('D_u_note')==GROUP_D_U_NOTE else None
        return ui.TagList(ui.p(interpretation(result['nr'],result['nf'],values['corrected']),id='result-message',role='status'),ui.div(ui.tags.table(ui.tags.caption('Score impact and approximate rejection risk'),ui.tags.tbody(*rows)),class_='table-scroll'),note)

    @render.ui
    def curve(): return state()['chart'] if state() else ui.p('Calculate to view the curve.')

    @reactive.effect
    @reactive.event(input.run_mc)
    async def run_mc():
        result=state(); mc.set('Running Monte Carlo check.')
        if result is None: mc.set('Error: complete a valid calculation first.'); return
        try:
            r=input.mc_R(); seed=input.mc_seed()
            if r is None or int(r)!=r or r<1: raise ValueError('The number of Monte Carlo repeats must be a positive integer.')
            if seed is None or seed<0 or int(seed)!=seed: mc.set('Error: the simulation seed must be a nonnegative integer.'); return
            check=await asyncio.to_thread(mc_check,result['params'],result['nr'],result['nf'],int(r),int(seed))
            mc.set(f"Monte Carlo: {check['rejected']}/{check['R']} = {check['rate']:.6g}; 99% Wilson interval [{check['interval'][0]:.6g}, {check['interval'][1]:.6g}]. Equal latent means; two-sided Welch test at 5%.")
        except Exception as exc: mc.set('Error: '+english(exc))

    @render.ui
    def mc_result(): return ui.p(mc() or 'Run a Monte Carlo check after calculating.',role='status',id='mc-status')

app=App(app_ui,server)
