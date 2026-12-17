import base64
import json


def replication_gallery(stage):
    """Package the eight figures with keyboard navigation, source links and editable downloads."""
    paper = "https://doi.org/10.1038/s41592-025-02772-6"
    wessels = "https://pmc.ncbi.nlm.nih.gov/articles/PMC10030154/"
    entries = [
        ("scorecard", "Scorecard", "The left side scores four programs. The right side ranks a new gene-wise fit against one published roster. The scores use different units.", paper),
        ("calibration", "Ridge controls", "Sum-only ridge accounts for almost all the distance improvement. The extra features have an uncertain incremental benefit.", paper),
        ("retrieval", "Interactions", "The ranking changes with the fraction of false discoveries allowed. Even at 20%, ridge recovers fewer than six in every hundred labeled responses.", paper),
        ("sherlock", "SHERLOCK", "We compared two local methods with five aggregate scores from the lab’s notebook. Only the local methods have pair-level results here.", "https://github.com/azizilab/SHERLOCK_Reproducibility/blob/c8c7a3b05c6757a3398c29ceac8918d37afbec02/scripts/norman/1_norman_analysis.ipynb"),
        ("norman-network","K562 network","Gold identifies two links with related evidence. The original study reported the CBL + CNN1 interaction in the same screen.", "https://pubmed.ncbi.nlm.nih.gov/31395745/"),
        ("wessels-network","THP-1 network","The original study followed up a specific target pair using protein measurements. Our RNA associations have a different endpoint.", wessels),
        ("relationships","Edge recovery","Compare each forecast with the RNA column. G1/S and glycolysis use identical marker sets in both screens. The remaining programs differ.", wessels),
        ("replication","Replication","Each screen has its own fitted model. Both benefit from correcting addition. Using the strongest correlation to select a neighbor has less consistent support.", wessels),
    ]
    slides = []
    for key, label, text, url in entries:
        images = [base64.b64encode((stage / f"{key}.{ext}").read_bytes()).decode() for ext in ("png","svg")]
        slides.append([key, label, text, url, *images])
    return """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>CDSE · Evidence atlas</title>
<style>
*{box-sizing:border-box}body{margin:0 auto;max-width:1520px;padding:15px 2vw 20px;background:#f1f5f8;color:#153447;font:15px/1.45 system-ui,sans-serif}
header,nav,footer,.links{display:flex;align-items:center;gap:9px;flex-wrap:wrap}header,footer{justify-content:space-between}
header{margin-bottom:12px}strong{font-size:19px}#position{font-weight:600;color:#546a78}button,a{font:inherit;font-size:14px;font-weight:550;cursor:pointer;background:#fff;color:#1b4257;text-decoration:none;padding:7px 12px;border:1px solid #cbd8df;border-radius:6px}button[aria-pressed=true]{color:white;background:#005f58;border-color:#005f58}button:hover,a:hover{border-color:#027465}
main{margin:12px 0;background:white;border:1px solid #dbe5ea;border-radius:6px}img{display:block;object-fit:contain;width:100%;height:min(66vh,60vw);cursor:zoom-in}img.zoom{height:auto;cursor:zoom-out}#caption{margin:0;max-width:820px}footer{gap:14px}a{color:#075c5a}
@media(max-width:720px){body{padding:12px}nav{gap:5px}button,a{font-size:13px;padding:5px 8px}img{height:auto}}
</style><header><strong>CDSE &nbsp; / &nbsp; Evidence atlas</strong><div class="links"><button id="back" aria-label="Previous figure">←</button><span id="position"></span><button id="next" aria-label="Next figure">→</button></div></header>
<nav aria-label="Figures"></nav><main><img id="plot" alt="" title="Click to enlarge"></main>
<footer><p id="caption" aria-live="polite"></p><div class="links"><a id="paper" target="_blank" rel="noopener noreferrer">Study source ↗</a><a id="png">PNG ↓</a><a id="svg">Editable SVG ↓</a></div></footer>
<script>const data=""" + json.dumps(slides) + """;
const el=id=>document.getElementById(id); let i=0;
function show(k){
 i=(k+data.length)%data.length;
 const [key,label,desc,url,png,svg]=data[i];
 el('plot').src='data:image/png;base64,'+png;el('plot').alt=label+'. '+desc;
 el('caption').textContent=desc;el('paper').href=url;el('position').textContent=(i+1)+' / '+data.length;
 el('png').href=el('plot').src;el('png').download=key+'.png';
 el('svg').href='data:image/svg+xml;base64,'+svg;el('svg').download=key+'.svg';
 document.querySelectorAll('nav button').forEach((b,j)=>b.setAttribute('aria-pressed',i===j));
}
data.forEach((v,k)=>{const b=document.createElement('button');b.textContent=v[1];b.onclick=()=>show(k);document.querySelector('nav').append(b)});
el('back').onclick=()=>show(i-1);el('next').onclick=()=>show(i+1);el('plot').onclick=()=>el('plot').classList.toggle('zoom');
onkeydown=e=>{if(e.key==='ArrowRight')show(i+1);if(e.key==='ArrowLeft')show(i-1)};show(0);
</script></html>"""
