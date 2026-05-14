"""Explain atomic Bader populations without inventing pairwise electron transfer."""
from pathlib import Path
import csv, html, json
import numpy as np
from ase.data import covalent_radii
from ase.neighborlist import neighbor_list

def role(q,tol=.01):
    return 'donor-like / electron-depleted' if q>tol else 'acceptor-like / electron-enriched' if q < -tol else 'near-neutral'

def write_charge_report(atoms,rows,report,output):
    output=Path(output);tol=.01
    for r in rows:
        r['electron_gain_vs_neutral_e']=-r['net_charge_e']
        r['role']=role(r['net_charge_e'],tol)
    def save_csv(name,data,keys):
        with (output/name).open('w',newline='',encoding='utf-8') as f:
            w=csv.DictWriter(f,fieldnames=keys,extrasaction='ignore');w.writeheader();w.writerows(data)
    save_csv('bader_charges.csv',rows,list(rows[0]))
    save_csv('atom_index.csv',rows,['atom','label','element','source_user_id','source_xsd_id','x_A','y_A','z_A'])
    ii,jj,shifts,distances=neighbor_list('ijSd',atoms,1.25*covalent_radii[atoms.numbers],self_interaction=False)
    pairs=[];seen=set()
    for i,j,shift,distance in zip(ii,jj,shifts,distances):
        if i==j:continue
        if i>j:i,j,shift=j,i,-shift
        key=(int(i),int(j),*map(int,shift))
        if key in seen:continue
        seen.add(key)
        a,b=rows[i],rows[j];qa,qb=a['net_charge_e'],b['net_charge_e']
        direction='No donor/acceptor direction inferred'
        donor=acceptor=''
        if qa>tol and qb < -tol:donor,acceptor=a['label'],b['label']
        elif qb>tol and qa < -tol:donor,acceptor=b['label'],a['label']
        if donor:direction=donor+' -> '+acceptor+' (polarity indication only)'
        pairs.append(dict(atom_i=a['atom'],label_i=a['label'],atom_j=b['atom'],label_j=b['label'],
            periodic_image_j=','.join(map(str,shift)),distance_A=float(distance),charge_i_e=qa,charge_j_e=qb,
            donor_like_atom=donor,acceptor_like_atom=acceptor,direction=direction,pair_transfer_e='not determined by Bader charges'))
    pairs.sort(key=lambda p:(p['atom_i'],p['atom_j'],p['distance_A']))
    keys=['atom_i','label_i','atom_j','label_j','periodic_image_j','distance_A','charge_i_e','charge_j_e','donor_like_atom','acceptor_like_atom','direction','pair_transfer_e']
    save_csv('neighbor_charge_polarity.csv',pairs,keys)
    donor_count=sum(r['net_charge_e']>tol for r in rows);acceptor_count=sum(r['net_charge_e'] < -tol for r in rows)
    loss=sum(max(r['net_charge_e'],0) for r in rows);gain=sum(max(-r['net_charge_e'],0) for r in rows)
    explanation=[
        'Charge is defined as pseudopotential ionic valence minus the Bader electron population. A positive value denotes electron depletion (donor-like); a negative value denotes electron enrichment (acceptor-like), relative to the neutral valence reference.',
        f'Atoms within ±{tol:.2f} e are labelled near-neutral. This is a reporting threshold, not a calculated uncertainty. Values are not rounded before classification.',
        'Bader atom index is the 1-based atom order in the density cube. Labels combine element and that global index (for example Fe64). Materials Studio UserID and XSD ID are retained when available; blank source IDs mean they were not available, not that they equal the Bader index.',
        'Neighbor arrows run from a positively charged atom toward a negatively charged neighbor. They indicate charge polarity consistent with donation, not a measured electron-flow path or a pair-specific transfer amount. An atom can interact with several neighbors, and its net charge cannot be assigned uniquely to any one bond.',
        'Neighbors are geometric candidates within 1.25 times the sum of covalent radii, including periodic images. This distance rule is not a bond-order calculation. The periodic-image column gives the lattice translation applied to atom j.',
        'For charge transfer between fragments, compare matched combined-system and isolated-fragment calculations at the same geometry, density reference, grid and electronic settings. A single Bader analysis does not establish which particular atom supplied electrons to another atom.',
        report['limitations']]
    summary=f'{len(rows)} atoms: {donor_count} donor-like, {acceptor_count} acceptor-like, {len(rows)-donor_count-acceptor_count} near-neutral. Summed electron depletion = {loss:.6f} e; enrichment = {gain:.6f} e; net atomic charge = {loss-gain:+.6f} e. These sums are relative to neutral valence populations, not pairwise transferred electrons.'
    report.update(reporting_threshold_e=tol,interpretation=explanation,charge_summary=summary,neighbors=pairs)
    (output/'bader_report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    head=['Index','Label','MS UserID','XSD ID','Bader electrons','Net charge (e)','Interpretation']
    body=[[str(r['atom']),r['label'],r['source_user_id'],r['source_xsd_id'],f"{r['bader_electrons']:.6f}",f"{r['net_charge_e']:+.6f}",r['role']] for r in rows]
    md='# Bader charge and atom-index report\n\n'+summary+'\n\n'
    md+='\n\n'.join(explanation)+'\n\n## Atomic charges\n\n'
    md+='| '+' | '.join(head)+' |\n| '+' | '.join(['---']*len(head))+' |\n'
    md+='\n'.join('| '+' | '.join(row)+' |' for row in body)
    md+='\n\n## Neighbor polarity\n\nAll geometric pairs, periodic-image indices and inferred polarity directions are in `neighbor_charge_polarity.csv`. No pair-specific electron transfer is claimed.\n'
    (output/'BADER_REPORT.md').write_text(md,encoding='utf-8')
    esc=lambda x:html.escape(str(x))
    table='<table><tr>'+''.join('<th>'+esc(x)+'</th>' for x in head)+'</tr>'+''.join('<tr>'+''.join('<td>'+esc(x)+'</td>' for x in row)+'</tr>' for row in body)+'</table>'
    pairtable='<table><tr><th>Pair</th><th>Distance (Å)</th><th>Image of j</th><th>Polarity direction</th></tr>'+''.join('<tr><td>'+esc(p['label_i']+' / '+p['label_j'])+'</td><td>'+f"{p['distance_A']:.4f}"+'</td><td>'+esc(p['periodic_image_j'])+'</td><td>'+esc(p['direction'])+'</td></tr>' for p in pairs)+'</table>'
    doc='<!doctype html><html><meta charset="utf-8"><title>Bader charge report</title><style>body{font:16px system-ui;max-width:1200px;margin:40px auto;padding:20px;color:#18334b}table{border-collapse:collapse;width:100%;font-size:14px}th,td{padding:8px;border:1px solid #d1dbe3;text-align:left}th{background:#eaf0f5}h1,h2{color:#123b61}p{line-height:1.6}</style><h1>Bader charge and atom-index report</h1><p>'+esc(summary)+'</p>'+''.join('<p>'+esc(t)+'</p>' for t in explanation)+'<h2>Atomic charges</h2>'+table+'<h2>Neighbor polarity (not pairwise transfer)</h2>'+pairtable+'</html>'
    (output/'BADER_REPORT.html').write_text(doc,encoding='utf-8')
