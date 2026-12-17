import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .departure_null import departure_null
from .departure_programs import PROGRAMS
from .departure_rho import departure_rho
from .departure_stability import departure_stability


def departure_tables(profiles, symbols, groups):
    """Compare every edge with independent measurements, technical stress tests and matched controls."""
    labels = np.array(list(PROGRAMS.values()))
    ix = np.triu_indices(len(groups),1)
    ids = dict(program_a=labels[ix[0]],program_b=labels[ix[1]])
    w = profiles["Wessels"]["summary"]
    cross = departure_rho(w["shared"], w["measured"])
    edge = pd.DataFrame(dict(**ids, forward=cross[ix], reverse=cross.T[ix], crossed_mean=(cross+cross.T)[ix]/2))
    stats, maxima, strata = departure_null(profiles, groups)
    for key,col in stats.items():
        edge[key] = col
    views, nodes, errors, checks, events, scores, split_rows, audit = [], [], [], [], [], [], [], []
    stable = np.ones(len(edge),dtype=bool)
    agreement = np.diag(cross)
    for screen,p in profiles.items():
        prefix = "N" if screen=="Norman" else "W"
        x = p["summary"]
        for name in ("measured","partner","shared"):
            if name not in x:
                continue
            check = departure_stability(p,name,groups)
            edge[prefix+"_"+name] = check["rho"]
            views.append(check["rho"])
            checks.append(pd.DataFrame(dict(**ids,screen=screen,view=name,**check)))
            for key in ("parent_stable","marker_stable","centered_stable"):
                stable &= check[key]
        counts = {k:np.column_stack([p[k][:,g].sum(1) for g in groups]) for k in ("measured","hits","calls")}
        for name in ("measured","hits"):
            active = (counts[name]>0).astype(int)
            edge[prefix+"_joint_"+name] = (active.T @ active)[ix]
        meta = dict(screen=screen, pairs=len(p["pairs"]), appearances=p["repeats"].sum(),
                    total_positives=p["all_positive"], total_hits=p["all_hits"], budget=p["budget"],
                    boundary_tie=p["boundary_tie"])
        for field,table in counts.items():
            meta[field+"_events"] = table.sum()
            meta[field+"_pairs"] = (table>0).any(1).sum()
            meta[field+"_multi"] = ((table>0).sum(1)>=2).sum()
        audit.append(meta)
        for j,g in enumerate(groups):
            i,k = np.where((p["measured"]|p["calls"])[:,g])
            columns = g[k]
            events.append(pd.DataFrame(dict(screen=screen, pair=p["pairs"][i], program=labels[j],
                gene=symbols[columns], positive=p["measured"][i,columns], called=p["calls"][i,columns],
                recovered=p["hits"][i,columns], signed_score=p["signals"]["partner"][i,columns],
                residual=p["signals"]["measured"][i,columns])))
        for name,v in x.items():
            scores.append(pd.DataFrame(v,columns=labels).assign(screen=screen, pair=p["pairs"],
                                                               appearances=p["repeats"],view=name))
        for target in (["measured"] if prefix=="N" else ["shared","measured"]):
            measured = departure_rho(x[target])[ix]
            for method in ("partner","singles_tail","ridge","no_change"):
                pred = departure_rho(x[method])[ix]
                node_r = np.diag(departure_rho(x[method], x[target]))
                if method=="partner" and target=="measured":
                    agreement = np.minimum(agreement,node_r)
                errors.append(dict(screen=screen,reference=target,method=method,
                    edge_mae=abs(pred-measured).mean(), edge_rank=spearmanr(pred,measured).statistic,
                    signs=(pred*measured>0).sum(), median_node_rho=np.median(node_r)))
                include_events = method=="partner" and target=="measured"
                nodes.append(pd.DataFrame(dict(screen=screen,reference=target,method=method,program=labels,
                    markers=list(map(len,groups)),rho=node_r,
                    positive=counts["measured"].sum(0) if include_events else np.nan,
                    recovered=counts["hits"].sum(0) if include_events else np.nan,
                    calls=counts["calls"].sum(0) if include_events else np.nan,
                    array_agreement=np.diag(cross) if prefix=="W" else np.nan)))
                if method!="partner" and target=="measured":
                    edge[prefix+"_"+method] = pred
        if prefix=="N":
            for split,(mask,signed) in enumerate(p["splits"],1):
                v = np.column_stack([signed[:,g].mean(1) for g in groups])
                split_rows.append(pd.DataFrame(dict(**ids, split=split, pairs=mask.sum(),
                    measured=departure_rho(x["measured"][mask])[ix], predicted=departure_rho(v)[ix])))
    matrix = np.stack(views)
    expected = np.maximum(0,np.maximum(matrix.min(0),-matrix.max(0)))
    np.testing.assert_allclose(expected,edge.weakest,rtol=0,atol=1e-12)
    edge["stable"] = stable
    edge["min_node_agreement"] = np.minimum(agreement[ix[0]],agreement[ix[1]])
    sign = np.sign(edge.N_measured)
    edge["cross_check"] = (sign*edge.forward>=.30) & (sign*edge.reverse>=.30)
    edge["event_support"] = (edge.N_joint_hits>=5) & (edge.W_joint_hits>=5)
    edge["continuous_candidate"] = ((edge.weakest>=.30) & edge.stable & edge.cross_check &
                                    (edge.min_node_agreement>=.30) & (edge.max_p<=.05))
    edge["supported"] = edge.event_support & edge.continuous_candidate
    mapping = {i:name for name,g in zip(labels,groups,strict=True) for i in g}
    genes = pd.DataFrame(dict(symbol=symbols,stratum=strata,program=[mapping.get(i,"") for i in range(len(symbols))]))
    return {"edges":edge, "nodes":pd.concat(nodes), "models":pd.DataFrame(errors), "stability":pd.concat(checks),
            "events":pd.concat(events), "profiles":pd.concat(scores), "norman-splits":pd.concat(split_rows),
            "screens":pd.DataFrame(audit), "markers":genes, "null-maxima":pd.DataFrame({"maximum":maxima})}
