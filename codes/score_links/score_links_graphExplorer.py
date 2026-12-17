from itertools import combinations
import json

from .ensemble_display import PRIMARY_PROGRAMS
from .plot_graph_network import NODES


def graph_explorer(relationships, single):
    """Bundle measured and estimated edges for offline comparison on two separate cohorts."""
    pairs = list(combinations(PRIMARY_PROGRAMS, 2))
    keys = ["program_a", "program_b"]
    names = {"all": "All programs", "graph": "Strongest neighbor", "own": "Own program",
             "random": "Random neighbor · mean", "uniform": "Equal weights", "weighted": "Cell resampling weights",
             "addition": "Addition"}
    cohorts = []
    for name, table, column in (("104 double activations", relationships, "observed_rho"),
                                ("105 single activations", single, "measured_rho")):
        models = []
        if column == "observed_rho":
            groups = [(title, table.loc[table.model.eq(key)]) for key, title in names.items()]
        else:
            groups = []
            for model, title in (("pca", "PCA"), ("scgpt", "scGPT")):
                for mask, label in (("unmasked", "unmasked"), ("markers", "markers hidden"),
                                    ("random_01", "control 1"), ("random_02", "control 2"), ("random_03", "control 3")):
                    groups.append((f"{title} · {label}", table.loc[table.model.eq(model) & table["mask"].eq(mask)]))
        for label, frame in groups:
            data = frame.set_index(keys, verify_integrity=True).loc[pairs]
            observed = data[column].to_list()
            predicted = data.predicted_rho.to_list()
            gap = data.absolute_gap.mean() if "absolute_gap" in data else (data[column] - data.predicted_rho).abs().mean()
            models.append({"label": label, "values": predicted, "gap": gap})
        cohorts.append({"label": name, "observed": observed, "models": models})
    payload = json.dumps({"nodes": list(NODES.values()), "cohorts": cohorts}, allow_nan=False)
    return """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Program relationships · Norman K562</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f5f8fa;color:#132f42;font:15px/1.45 -apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif}
main{max-width:1150px;margin:auto;padding:30px 26px}h1{font-size:clamp(25px,3vw,36px);line-height:1.1;margin:7px 0 13px;letter-spacing:-1px}
.kicker{color:#006b68;font-size:12px;letter-spacing:2px;font-weight:750}p{margin:7px 0;color:#4b6271}
.controls,.pair,.legend,.head{display:flex;gap:16px;align-items:center;flex-wrap:wrap}.controls{margin:24px 0 16px}
label{font-size:12px;font-weight:650;color:#475f6e}select{display:block;margin-top:5px;padding:8px 32px 8px 10px;min-width:210px;font:600 15px/1.2 inherit;
font-family:inherit;font-size:15px;color:#163747;background:#fff;border:1px solid #b2c6d2;border-radius:7px}
.legend{margin-left:auto;align-self:end;padding-bottom:8px;font-size:13px}.pos{color:#057485}.neg{color:#ba431e}
.panel{flex:1;min-width:0;background:white;border:1px solid #d4e1e8;border-radius:12px;padding:14px 18px 7px}
.head{justify-content:space-between;gap:6px}.head strong{font-size:17px}.head small{color:#50697a}
svg{width:100%;display:block}svg text{font-family:inherit;text-anchor:middle;dominant-baseline:central;font-weight:700}
.focus [data-edge]:not(.active){opacity:.14}g[data-edge]{cursor:pointer;transition:opacity .12s}
.rows{margin-top:17px;border-top:1px solid #c7d8e0}button,.cols{display:grid;grid-template-columns:2fr 1fr 1fr 1fr;text-align:right;width:100%;padding:7px 16px;gap:8px;align-items:center}
button{border:0;border-bottom:1px solid #dbe5ea;cursor:pointer;background:transparent;color:inherit;font-size:14px;font-family:inherit;font-variant-numeric:tabular-nums}
button:hover,button.active{background:#dfeff2}button span:first-child,.cols span:first-child{text-align:left}button span:first-child{font-weight:600}
.cols{font-weight:650;color:#506979;font-size:12px}footer{margin-top:14px;font-size:13px;color:#465f70}
@media(max-width:730px){main{padding:20px 12px}.pair{display:block}.panel{margin-bottom:8px}.legend{margin:0}select{min-width:160px}.cols,button{padding:9px 4px;font-size:12px}label,select{width:100%}}
</style>
<main><div class="kicker">NORMAN K562 &nbsp; / &nbsp; RNA PROGRAMS</div>
<h1>Which relationships change?</h1>
<p>Compare six Spearman correlations with measured RNA. Choose a row or a line to trace the same relationship in both networks.</p>
<div class="controls"><label>Experiment<select id="cohort"></select></label><label>Comparison<select id="model"></select></label>
<div class="legend"><b class="pos">━ Positive</b><b class="neg">━ Negative</b> Thicker lines indicate stronger associations.</div></div>
<div class="pair"><div class="panel"><div class="head"><strong>Measured RNA</strong><small>Reference</small></div><div id="reference"></div></div>
<div class="panel"><div class="head"><strong id="title"></strong><small id="gap"></small></div><div id="comparison"></div></div></div>
<div class="rows"><div class="cols"><span>Program pair</span><span>RNA</span><span>Estimate</span><span>Change in ρ</span></div><div id="list"></div></div>
<footer id="note"></footer><footer>Lines describe co-response across interventions. Their signs do not establish activation or inhibition. Select an active row again to reset.</footer></main>
<script>
const data=__DATA__, el=id=>document.getElementById(id), nodes=data.nodes, sets=data.cohorts;
const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], xy=[[265,42],[63,265],[265,183],[467,265]];
const fmt=v=>(v>=0?'+':'−')+Math.abs(v).toFixed(3);
let selected=-1;
function focusEdge(k){
 selected=k===selected?-1:k;
 document.querySelectorAll('svg').forEach(s=>s.classList.toggle('focus', selected>=0));
 document.querySelectorAll('[data-edge]').forEach(e=>{const on=+e.dataset.edge===selected;e.classList.toggle('active',on);
 if(e.tagName==='BUTTON')e.setAttribute('aria-pressed',on);});
}
function network(values){
 let out='<svg viewBox="0 0 530 309" role="img" aria-label="Signed program correlations, with values in the following table">';
 pairs.forEach(([a,b],j)=>{
 let [x,y]=xy[a],[v,w]=xy[b],cx=(x+v)/2,cy=(y+w)/2,r=values[j],c=r>=0?'#087D91':'#C64C24';
 out+='<g data-edge="'+j+'"><line x1="'+x+'" x2="'+v+'" y1="'+y+'" y2="'+w+'" stroke="'+c+'" stroke-width="'+(1+13*Math.abs(r))+'"/>'+
 '<rect fill="white" x="'+(cx-31)+'" y="'+(cy-11)+'" width="62" height="22" rx="4"/><text fill="'+c+'" x="'+cx+'" y="'+cy+'">'+fmt(r)+'</text></g>';
 });
 nodes.forEach((n,j)=>{let [x,y]=xy[j];out+='<circle cx="'+x+'" cy="'+y+'" r="32" fill="'+n[4]+'" stroke="'+n[5]+'" stroke-width="2"/><text fill="'+n[5]+'" x="'+x+'" y="'+y+'">'+n[2]+'</text>';});
 return out+'</svg>';
}
function showModel(){
 const i=+el('cohort').value,s=sets[i],m=s.models[+el('model').value];
 el('title').textContent=m.label;el('gap').textContent='Mean absolute gap   '+m.gap.toFixed(3);
 el('reference').innerHTML=network(s.observed);el('comparison').innerHTML=network(m.values);
 el('list').innerHTML=pairs.map(([a,b],j)=>'<button data-edge="'+j+'" aria-pressed="false"><span>'+nodes[a][3]+' + '+nodes[b][3]+'</span><span>'+fmt(s.observed[j])+'</span><span>'+fmt(m.values[j])+'</span><span>'+fmt(m.values[j]-s.observed[j])+'</span></button>').join('');
 el('note').textContent=i?'Single targets · The frozen RNA scores stay fixed. Each control hides 21 other genes matched on abundance and detection.':'Development pairs · Every prediction holds out the double. Random-neighbor correlations and absolute gaps are averaged separately over 81 maps.';
 document.querySelectorAll('[data-edge]').forEach(e=>e.addEventListener('click',()=>focusEdge(+e.dataset.edge)));
 let last=selected;selected=-1;focusEdge(last);
}
function showCohort(){
 el('model').innerHTML=sets[+el('cohort').value].models.map((m,i)=>'<option value="'+i+'">'+m.label+'</option>').join('');showModel();
}
el('cohort').innerHTML=sets.map((s,i)=>'<option value="'+i+'">'+s.label+'</option>').join('');
el('cohort').onchange=showCohort;el('model').onchange=showModel;showCohort();
</script></html>""".replace("__DATA__", payload)
