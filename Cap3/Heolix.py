import math
import sys
import os
import json
import argparse
import glob
import numpy as np
import matplotlib.pyplot as plt # type: ignore
import pandas as pd
from Bio import SeqIO
import argparse
import multiprocessing
from functools import partial
from datetime import datetime
from matplotlib.lines import Line2D # type: ignore
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import PPBuilder


SCAN_MIN = 14
SCAN_MAX = 26
CAL_MIN = 18      # fallback si parameters.json no declara _calibrated_on.window
CAL_MAX = 18


SHORT_HELIX_MIN = 8


def resolve_geometry_params(params, geo_key, verbose=True):
    geo_cals = params.get('geometry_calibrations')
    if not geo_cals or geo_key not in geo_cals:
        if verbose and geo_key not in ('1', 1):
            geo_name = params.get('helix_types', {}).get(geo_key, {}).get('name', geo_key)
            print(f"[!] There is no dedicated calibration for the geometry. '{geo_name}'. "
                  f"The upper-level thresholds are used, calibrated on "
                  f"Alpha helix (100 deg): the classification in this geometry is "
                  f"EXPLORATORY, not backed by the benchmark.", flush=True)
        return params

    cal = geo_cals[geo_key]
    out = dict(params)
    for block in ('classification_thresholds', 'consensus_settings'):
        if block in cal:
            out[block] = cal[block]
    if verbose:
        geo_name = params.get('helix_types', {}).get(geo_key, {}).get('name', geo_key)
        ang = cal.get('angle', '?')
        print(f">>> Umbrales: calibracion propia de '{geo_name}' ({ang} deg).", flush=True)
    return out
from Bio.PDB.Polypeptide import is_aa, protein_letters_3to1

def _scale_hash(scale_data):
    import hashlib
    vals = scale_data.get('values', {})
    s = "|".join(f"{k}:{vals[k]}" for k in sorted(vals))
    s += f"|rev:{bool(scale_data.get('reverse', False))}"
    return hashlib.sha256(s.encode()).hexdigest()[:12]


class Helix:
    def __init__(self, seq, id_seq, scale_data, params, pka_key, boman_key, ph, angle, rise, geo_name, start_pos=0,
                 parent_seq=None, all_scales=None):
        self.id = id_seq
        self.start_pos= start_pos
        self.seq = seq.upper()
        self.scale = scale_data
        self.params = params
        self.ph = ph
        self.angle_step = angle
        self.rise = rise
        self.geo_name = geo_name
        self.n = len(self.seq)
        self.prolines = [i for i, aa in enumerate(self.seq) if aa == 'P']
        self.has_kink = len(self.prolines) > 0

        self.parent_seq = (parent_seq.upper() if parent_seq else self.seq)
        self.is_window = (self.parent_seq != self.seq)

        self.all_scales = all_scales or {}

        self.scale_sd = self._calc_scale_sd()
        self.mean_h = self._calc_mean_hydrophobicity()

        self.uh, self.m_angle = self._calc_moment_and_angle()

        self.uh_z = round(self.uh / self.scale_sd, 3) if self.scale_sd else 0.0
        self.mean_h_z = round(self.mean_h / self.scale_sd, 3) if self.scale_sd else 0.0

        self.charge = self._calc_net_charge(pka_key)
        self.boman = self._calc_boman(boman_key)

        self.parent_charge = (self._calc_net_charge(pka_key, seq=self.parent_seq)
                              if self.is_window else self.charge)
        self.parent_boman = (self._calc_boman(boman_key, seq=self.parent_seq)
                             if self.is_window else self.boman)
        self.selectivity = self._predict_selectivity()

        self.amph_score = self._calc_amph_score()

        self.rhi = self._calc_rhi()
        self.composition = self._analyze_composition()
        self.depth_geo = self._calc_geometric_depth()
        self.asymmetry = self._calc_charge_asymmetry()
        self.flexibility = self._calc_flexibility_index()
        self.hydro_sector = self._calc_hydrophobic_sector()
        self.snorkeling = self._calc_snorkeling_potential()   # descriptor, no clasifica
        self.dg_ww = self._calc_ww_depth()
        self.stability_dg = self._calc_pace_stability() 
        self.stability_agadir = self._estimate_agadir_stability()
        self.classification = self._classify_helix()

    def _get_val(self, aa):
        val = self.scale['values'].get(aa, 0)
        return -val if self.scale.get('reverse', False) else val

    def _calc_scale_sd(self):
        vals = [self._get_val(aa) for aa in "ARNDCQEGHILKMFPSTWYV"]
        mean = sum(vals) / len(vals)
        var = sum((v - mean) ** 2 for v in vals) / len(vals)
        sd = math.sqrt(var)
        return sd if sd > 1e-9 else 1.0

    def _calc_mean_hydrophobicity(self):
        return round(sum(self._get_val(aa) for aa in self.seq) / self.n, 3)

    #funciones de calculo
    #classify aa for each entry
    def _analyze_composition(self):
        non_polar = sum(1 for aa in self.seq if aa in "AILVMFPW")
        pol_gly = sum(1 for aa in self.seq if aa in "STNQYG")
        return {"non_polar_pct": round((non_polar/self.n)*100, 1), "pol_gly_pct": round((pol_gly/self.n)*100, 1)}

    def _calc_geometric_depth(self):
        bulky = sum(1 for aa in self.seq if aa in 'FWYLI')
        return round((self.uh * 0.7) + (bulky / self.n * 0.3), 3)

    def _calc_moment_and_angle(self):
        sum_sin = sum_cos = 0
        for i, aa in enumerate(self.seq):
            h = self._get_val(aa)
            rad = math.radians(i * self.angle_step)
            sum_sin += h * math.sin(rad)
            sum_cos += h * math.cos(rad)
        uh = math.sqrt(sum_sin**2 + sum_cos**2) / self.n
        m_angle = math.degrees(math.atan2(sum_sin, sum_cos)) % 360
        return round(uh, 3), m_angle
    
    def _calc_net_charge(self, pka_key, seq=None):
        target = (seq or self.seq)
        # scale dicctionary
        pka_scales = self.params.get('pka_scales', {})
        
        #look for the scale if it doestn exist it use default if not use the first one in the json file
        scale_config = pka_scales.get(pka_key) or pka_scales.get('standard') or list(pka_scales.values())[0]
        
        vals = scale_config['values']        
        charge = 10**(vals['N-term'] - self.ph) / (1 + 10**(vals['N-term'] - self.ph))
        charge -= 10**(self.ph - vals['C-term']) / (1 + 10**(self.ph - vals['C-term']))
        for aa in target:
            if aa in ['K', 'R', 'H']: 
                pk = vals.get(aa, 7.0) # Fallback para el aminoácido individual
                charge += 10**(pk - self.ph) / (1 + 10**(pk - self.ph))
            elif aa in ['D', 'E', 'C', 'Y']: 
                pk = vals.get(aa, 4.0)
                charge -= 10**(self.ph - pk) / (1 + 10**(self.ph - pk))
        return round(charge, 2)

    def _calc_snorkeling_potential(self):
        pos_set = set(self.params.get('salt_bridges', {}).get('positive', ['K', 'R', 'H']))
        ss = sc = 0.0
        n_pos = 0
        for i, aa in enumerate(self.seq):
            if aa in pos_set:
                rad = math.radians(i * self.angle_step)
                ss += math.sin(rad)
                sc += math.cos(rad)
                n_pos += 1
        if n_pos == 0 or (ss == 0 and sc == 0):
            return None   # sin residuos cationicos: el descriptor no esta definido
        cat_angle = math.degrees(math.atan2(ss, sc)) % 360
        diff = min(abs(cat_angle - self.m_angle), 360 - abs(cat_angle - self.m_angle))
        return round(diff, 1)

    def _calc_charge_asymmetry(self):
        pos_angles = [(i * self.angle_step) % 360 for i, aa in enumerate(self.seq) if aa in 'KR']
        if not pos_angles: return 0.0
        diffs = [min(abs(a - self.m_angle), 360 - abs(a - self.m_angle)) for a in pos_angles]
        return round(sum(1 for d in diffs if 70 <= d <= 110) / len(pos_angles), 2)

    def _calc_flexibility_index(self):
        flex = {'G': 1.0, 'P': 1.0, 'S': 0.8, 'N': 0.8, 'D': 0.7, 'A': 0.3}
        return round(sum(flex.get(aa, 0.5) for aa in self.seq) / self.n, 3)

    def _calc_hydrophobic_sector(self):
        hydro_pos = sorted([(i * self.angle_step) % 360 for i, aa in enumerate(self.seq) if self._get_val(aa) > 0])
        if not hydro_pos: return 0
        ext = hydro_pos + [hydro_pos[0] + 360]
        max_gap = max(ext[i+1] - ext[i] for i in range(len(ext)-1))
        return round(max(0, 360 - max_gap), 1)

    def _calc_ww_depth(self):
        return round(sum(self._get_val(aa) for aa in self.seq), 2)

    def _calc_boman(self, boman_key, seq=None):
        target = (seq or self.seq)
        b_vals = self.params['boman_scales'][boman_key]['values']
        return round(sum(b_vals.get(aa, 0) for aa in target) / len(target), 2)

    def _calc_rhi(self):
        face, back = [], []
        for i, aa in enumerate(self.seq):
            res_angle = (i * self.angle_step) % 360
            diff = min(abs(res_angle - self.m_angle), 360 - abs(res_angle - self.m_angle))
            val = self._get_val(aa)
            if diff <= 90: face.append(val)
            else: back.append(val)
        return round((sum(face)/len(face) if face else 0) - (sum(back)/len(back) if back else 0), 3)

    def _calc_pace_stability(self):
        pace_data = self.params.get('helix_propensity_pace')
        if not pace_data:
            return 0.0  # O un valor neutro
    
        prop_vals = pace_data.get('values', {})
        total_dg = sum(prop_vals.get(aa, 1.0) for aa in self.seq)
        return round(total_dg / self.n, 3)

    def _estimate_agadir_stability(self):
        propensity = {"A": 1.0, "L": 0.9, "M": 0.8, "K": 0.7, "R": 0.7, "F": 0.6}
        score = sum(propensity.get(aa, 0.3) for aa in self.seq)
        if self.has_kink: score *= 0.5
        return round(score / self.n, 3)
    
    def _protein_binding_flag(self):
        th = self.params.get('classification_thresholds', {})
        lim = th.get('boman_high_binding', 2.48)   # Boman (2003)
        if self.parent_boman > lim:
            return "High protein-binding potential (Boman > 2.48)"
        return "Below Boman threshold"

    def _predict_selectivity(self):
        th = self.params.get('classification_thresholds', {})
        if len(self.parent_seq) > th.get('free_peptide_max_len', 60):
            return "N/A (not a free peptide)"

        uh_z_min = self._thr('amphipathic_uh_z_min', 0.313)
        amp_chg = th.get('amp_charge_min', 3.0)
        q = self.parent_charge  

        if q >= amp_chg and self.uh_z > uh_z_min:
            return "Anionic (Bacterial-selective)"

        if self.uh_z > uh_z_min:
            return "Zwitterionic (Eukaryotic/Mammalian)"

        return "Low membrane selectivity"

    
    def _metrics_for_scale(self, scale_data):
        vals = scale_data['values']
        rev = scale_data.get('reverse', False)
        get = lambda aa: (-vals.get(aa, 0) if rev else vals.get(aa, 0))
        pool = [get(aa) for aa in "ARNDCQEGHILKMFPSTWYV"]
        m = sum(pool) / len(pool)
        sd = math.sqrt(sum((v - m) ** 2 for v in pool) / len(pool)) or 1.0
        ss = sc = 0.0
        for i, aa in enumerate(self.seq):
            h = get(aa); rad = math.radians(i * self.angle_step)
            ss += h * math.sin(rad); sc += h * math.cos(rad)
        uh = math.sqrt(ss ** 2 + sc ** 2) / self.n
        mh = sum(get(aa) for aa in self.seq) / self.n
        return uh / sd, mh / sd

    def _calc_amph_score(self):
        m = self.params.get('classification_thresholds', {}).get('amph_model')
        if not m:
            return None
        try:
            #coef condicionados a valores de las escalas
            hashes = m.get('scale_hash') or {}
            if isinstance(hashes, str):      # formato viejo: hash de una sola escala
                hashes = {m.get('scale'): hashes} if m.get('scale') else {}
            if isinstance(hashes, dict):
                for nm, exp in hashes.items():
                    sd_ref = self.all_scales.get(nm)
                    if sd_ref is None:
                        sd_ref = self.scale if nm == self.scale.get('_key') else None
                    if sd_ref is not None and _scale_hash(sd_ref) != exp:
                        if not getattr(Helix, '_warned_hash', False):
                            print(f"[!] warning: scale '{nm}' change since calibration "
                                  f"amph_model. threshold doesnt apply.")
                            print("    run calibrate.py. Using the uh_z threshold.")
                            Helix._warned_hash = True
                        return None

            ref = m.get('scale')   #ref scale for mean_h_z
            cache = {}

            def metrics(scale_key):
                if scale_key in cache:
                    return cache[scale_key]
                if scale_key == self.scale.get('_key'):
                    v = (self.uh_z, self.mean_h_z)
                else:
                    sd_data = self.all_scales.get(scale_key)
                    if sd_data is None:
                        raise KeyError(scale_key)
                    v = self._metrics_for_scale(sd_data)
                cache[scale_key] = v
                return v

            x = []
            for f in m['features']:
                if f.startswith('uh_z@'):
                    x.append(metrics(f.split('@', 1)[1])[0])
                elif f == 'uh_z':
                    x.append(metrics(ref)[0] if ref else self.uh_z)
                elif f == 'mean_h_z':
                    x.append(metrics(ref)[1] if ref else self.mean_h_z)
                elif f == 'charge':
                    x.append(self.charge)
                elif f == 'boman':
                    x.append(self.boman)
                else:
                    return None

            z = m['intercept']
            for xi, mu, sg, w in zip(x, m['mean'], m['std'], m['coef']):
                z += w * (xi - mu) / (sg if sg else 1.0)
            return 1.0 / (1.0 + math.exp(-max(-60.0, min(60.0, z))))
        except Exception:
            return None

    def _thr(self, name, default):
        th = self.params.get('classification_thresholds', {})
        by_scale = th.get(name + '_by_scale', {})
        scale_key = self.scale.get('_key')
        if scale_key and scale_key in by_scale:
            return by_scale[scale_key]
        return th.get(name, default)

    def _classify_helix(self):
        #measures from the json if it didnt find it use the default
        th = self.params.get('classification_thresholds', {})
        _thr = self._thr

        uh_z_lim   = _thr('amphipathic_uh_z_min', 0.32)   # uH/SD minimo para ser anfipatica
        tm_mh_z    = _thr('tm_mean_h_z_min',      0.10)   # <H>/SD minimo para ser TM
        tm_uh_z    = _thr('tm_uh_z_max',          0.85)   # una TM no puede ser muy anfipatica

        tm_chg     = th.get('tm_charge_max', 2.0)
        amp_chg    = th.get('amp_charge_min', 3.0)
        pace_lim   = th.get('pace_stability_max', 0.5)
        min_np     = th.get('min_nonpolar_pct', 25.0)
        stable_uh_z = th.get('stable_uh_z_max', 0.19)

        # Hydrophobic validation
        is_structurally_hydrophobic = self.composition["non_polar_pct"] >= min_np

        if (self.mean_h_z > tm_mh_z
                and self.uh_z < tm_uh_z
                and abs(self.charge) < tm_chg
                and is_structurally_hydrophobic):
            return "Transmembrane"

        score = self.amph_score
        if score is not None:
            is_amph = score > th.get('amph_model_cutoff', 0.5)
        else:
            is_amph = self.uh_z > uh_z_lim

        # Anfipatic: only if at least 25% of the AA are non Polar
        if is_structurally_hydrophobic and is_amph:
            q_cls = (self.parent_charge
                     if len(self.parent_seq) <= th.get('free_peptide_max_len', 60)
                     else self.charge)

            # 2. CATIONIC AMP-LIKE
            if q_cls >= amp_chg:
                return "Cationic Amphipathic (AMP-like)"

            # 3. ANFIPATICA NEUTRA (apolipoproteinas, sinucleinas, motivos de union a lipidos)
            
            return "Amphipathic (Interfacial/Structural)"

        # 4. STABLE STRUCTURAL: Low amphipaticity but very stable (Pace) Helices embedded in the core of soluble proteins
        if self.stability_dg < pace_lim and self.uh_z < stable_uh_z:
            return "Stable Structural (Soluble)"

        # 5. DEFAULT
        return "Soluble/Disordered"
    

    def _get_hydrophobic_face_list(self):
        face = []
        for i, aa in enumerate(self.seq):
            # calculate the angular position of each amino acid
            res_angle = (i * self.angle_step) % 360
        
            # If it s within 90° on each side (180° arc), it s part of the "face"
            diff = min(abs(res_angle - self.m_angle), 360 - abs(res_angle - self.m_angle))
        
            if diff <= 90:
                #synchronize with the PDB using start_pos
                global_idx = self.start_pos + i
                face.append(f"{aa}{global_idx}")
        return "-".join(face)
        
    def get_pdb_string(self):
        aa_3 = {'A':'ALA','R':'ARG','N':'ASN','D':'ASP','C':'CYS','Q':'GLN','E':'GLU','G':'GLY','H':'HIS','I':'ILE','L':'LEU','K':'LYS','M':'MET','F':'PHE','P':'PRO','S':'SER','T':'THR','W':'TRP','Y':'TYR','V':'VAL'}
        pdb_lines = []
        bend = 0
        atom_id = 1
        for i, aa in enumerate(self.seq):
            val_hidro = self._get_val(aa)
            if self.has_kink and i >= self.prolines[0]: bend = math.radians(25)
            base_rad = math.radians(i * self.angle_step) + bend
            ca_x, ca_y, ca_z = 2.3 * math.cos(base_rad), 2.3 * math.sin(base_rad), i * self.rise
            n_rad, c_rad = base_rad - math.radians(15), base_rad + math.radians(15)
            atoms = [
                ("N", 2.1 * math.cos(n_rad), 2.1 * math.sin(n_rad), ca_z - 0.5),
                ("CA", ca_x, ca_y, ca_z),
                ("C", 2.1 * math.cos(c_rad), 2.1 * math.sin(c_rad), ca_z + 0.5),
                ("O", 3.0 * math.cos(c_rad), 3.0 * math.sin(c_rad), ca_z + 0.7),
                ("CB", 3.8 * math.cos(base_rad), 3.8 * math.sin(base_rad), ca_z)
            ]
            res_name = aa_3.get(aa, 'UNK')
            for name, x, y, z in atoms:
                pdb_lines.append(f"ATOM  {atom_id:>5}  {name:<3} {res_name:>3} A{i+1:>4}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00{val_hidro:6.2f}")
                atom_id += 1
        pdb_lines.append("TER\nEND")
        return "\n".join(pdb_lines)

    def plot_wheel(self, path=None, scale_name="", dpi=100, scheme="detailed"):
        # 1. color map
        detailed_map = {
            'L': '#FFD700', 'I': '#FFD700', 'V': '#FFD700', 'M': '#FFD700',
            'F': '#DAA520', 'W': '#DAA520', 'Y': '#DAA520', 'A': '#FFFACD',
            'S': '#98FB98', 'T': '#98FB98', 'C': '#00FF7F', 'N': '#FFA500',
            'Q': '#FFA500', 'D': '#FF4500', 'E': '#FF4500', 'K': '#1E90FF',
            'R': '#1E90FF', 'H': '#87CEFA', 'G': '#E6E6FA', 'P': '#DA70D6'
            }
        hydro_map = {
            #polar basic
            'K': '#FF0000', 'R': '#FF0000', 'H': '#FF0000',
            #polar acid
            'D': '#0000FF', 'E': '#0000FF', 
            #polar uncharged
            'S': '#00FF00', 'T': '#00FF00', 'N': '#00FF00', 'Q': '#00FF00', 'C': '#00FF00',
            #nonpolar
            'A': '#FFFF00', 'G': '#FFFF00', 'V': '#FFFF00', 'I': '#FFFF00', 
            'L': '#FFFF00', 'F': '#FFFF00', 'M': '#FFFF00', 'W': '#FFFF00', 
            'Y': '#FFFF00', 'P': '#FFFF00' 
            }

        current_map = hydro_map if scheme == "hydro" else detailed_map
        fig, ax = plt.subplots(figsize=(9, 7))
        # Arrow before the legend to define the colour 
        a_color, a_lw, a_width = 'black', 1.5, 0.06
        if self.uh > 0.5:
            a_color, a_lw, a_width = '#FF0000', 3.5, 0.08
        elif self.uh > 0.3:
            a_color, a_lw, a_width = '#E67E22', 2.5, 0.07

        #leyenda
        if scheme == "hydro":
            legend_elements = [
                Line2D([0], [0], marker='o', color='w', label='Polar/Basic', markerfacecolor='#FF0000', markersize=10),
                Line2D([0], [0], marker='o', color='w', label='Polar/Acidic', markerfacecolor='#0000FF', markersize=10),
                Line2D([0], [0], marker='o', color='w', label='Polar/Uncharged', markerfacecolor='#00FF00', markersize=10),
                Line2D([0], [0], marker='o', color='w', label='Nonpolar', markerfacecolor='#FFFF00', markersize=10)
            ]
        else:
            legend_elements = [
                Line2D([0], [0], marker='o', color='w', label='Hydrophobic aliphatic (I/L/M/V)', markerfacecolor='#FFD700', markersize=10),
                Line2D([0], [0], marker='o', color='w', label='Aromatic (F/W/Y)', markerfacecolor='#DAA520', markersize=10),
                Line2D([0], [0], marker='o', color='w', label='Alanine (A)', markerfacecolor='#FFFACD', markersize=10),
                Line2D([0], [0], marker='o', color='w', label='Hydroxyl (S/T)', markerfacecolor='#98FB98', markersize=10),
                Line2D([0], [0], marker='o', color='w', label='Cysteine (C)', markerfacecolor='#00FF7F', markersize=10),
                Line2D([0], [0], marker='o', color='w', label='Amide (N/Q)', markerfacecolor='#FFA500', markersize=10),
                Line2D([0], [0], marker='o', color='w', label='Acid (D/E)', markerfacecolor='#FF4500', markersize=10),
                Line2D([0], [0], marker='o', color='w', label='Basic (K/R)', markerfacecolor='#1E90FF', markersize=10),
                Line2D([0], [0], marker='o', color='w', label='Histidine (H)', markerfacecolor='#87CEFA', markersize=10),
                Line2D([0], [0], marker='o', color='w', label='Glycine (G)', markerfacecolor='#E6E6FA', markersize=10),
                Line2D([0], [0], marker='o', color='w', label='Proline (P)', markerfacecolor='#DA70D6', markersize=10),
            ]
        
        legend_elements.append(Line2D([0], [0], color=a_color, lw=a_lw, label=rf'$\mu H$ ({self.uh:.2f})'))

        #Helix  draw
        coords = []
        for i in range(self.n):
            rad = math.radians(90 - (i * self.angle_step))
            coords.append((math.cos(rad), math.sin(rad)))
    
        for i in range(self.n - 1):
            ax.plot([coords[i][0], coords[i+1][0]], [coords[i][1], coords[i+1][1]], color='#555555', lw=1.5, alpha=0.3)
    
        for i, (x, y) in enumerate(coords):
            aa = self.seq[i]
            color = current_map.get(aa, '#FFFFFF')
            edge_w = 2.5 if i == 0 else 1.0
            circle = plt.Circle((x, y), 0.13, facecolor=color, edgecolor='black', lw=edge_w, zorder=3)
            ax.add_patch(circle)
            ax.text(x, y, f"{aa}\n{i+1}", ha='center', va='center', fontsize=8, weight='bold', zorder=4)
            if i == 0:
                ax.annotate('N-term', xy=(x, y), xytext=(x*1.3, y*1.3), arrowprops=dict(arrowstyle='->', color='blue'), color='blue', weight='bold')

        # Hydrophobic moment and legend
        if self.uh > 0.1:
            arrow_len = min(self.uh * 1.5, 0.9)
            arrow_rad = math.radians(90 - self.m_angle)
        
            if self.uh > 0.5:
                a_color, a_lw, a_width = '#FF0000', 3.0, 0.08
            elif self.uh > 0.3:
                a_color, a_lw, a_width = '#E67E22', 2.0, 0.07
            else:
                a_color, a_lw, a_width = 'black', 1.5, 0.06

            ax.arrow(0, 0, math.cos(arrow_rad)*arrow_len, math.sin(arrow_rad)*arrow_len, 
                    head_width=a_width, head_length=0.1, fc=a_color, ec=a_color, lw=a_lw, zorder=5)
        #final legend
        ax.legend(handles=legend_elements, loc='center left', bbox_to_anchor=(1.1, 0.5), title="Amino acid Properties", frameon=True)

        ax.set_xlim(-1.5, 1.5); ax.set_ylim(-1.5, 1.5); ax.set_aspect('equal'); ax.axis('off')
    
        if path:
            plt.savefig(path, bbox_inches='tight', dpi=dpi)
        plt.close(fig)
        
    def plot_radar(self, path, scale_name,dpi=100):
        # 1. uH: Strength of amphiphilicity
        # 2. Charge: Charge density (normalized)
        # 3. RHI: Face/back difference
        # 4. Depth: Penetration capacity (depth_geo function)
        # 5. Flex: Structural stability
        # 6. Boman: Protein-protein interaction potential
        labels = ['uH', 'Charge', 'RHI', 'Depth', 'Flex', 'Boman']
        values = [
            self.uh * 1.5,           # Scaling for visibility
            abs(self.charge) / 5,    # Normalized (assuming max load ~ 5)
            self.rhi / 2,            # Normalized
            self.depth_geo, 
            self.flexibility, 
            max(0.0, self.boman / 5)    # protein-binding potential (Boman); 0 for hydrophobic    
        ]
        
        angles = np.linspace(0, 2*np.pi, len(labels), endpoint=False).tolist()
        values += values[:1]
        angles += angles[:1]
        
        fig, ax = plt.subplots(figsize=(5,5), subplot_kw=dict(polar=True))
        ax.fill(angles, values, color='teal', alpha=0.3)
        ax.plot(angles, values, color='teal', linewidth=2)
        ax.set_xticks(angles[:-1])
        ax.set_xticklabels(labels)
        plt.title(f"Biophysical Profile: {self.id}", size=12, y=1.1)
        if path:
            plt.savefig(path, bbox_inches='tight', dpi=dpi)
        plt.close(fig)
        
        

    def get_mutation_report(self, results_list, scales_to_check):
        report = []
        report.append(f"MUTATION DIAGNOSIS: {self.id}")
        report.append("="*50)
        report.append("")
        for s_name in scales_to_check:
            # Filter the best window to the specific scale.
            scale_wins = [w for w in results_list if w.scale_name == s_name]
            if scale_wins:
                scale_wins.sort(key=lambda x: x.uh, reverse=True)
                report.append(f"Best window for {s_name}: {scale_wins[0].seq}")
                # added the engineering suggestions for that better window
                for sug in scale_wins[0].suggest_mutations():
                    report.append(f"  - {sug}")
        return "\n".join(report)

    def suggest_mutations(self):
        suggestions = []
        pos_res, neg_res = self.params['salt_bridges']['positive'], self.params['salt_bridges']['negative']
        for i, aa in enumerate(self.seq):
            res_angle = (i * self.angle_step) % 360
            diff = min(abs(res_angle - self.m_angle), 360 - abs(res_angle - self.m_angle))
            if diff <= 45 and aa in "STNQYDEKR":
                suggestions.append(f"Pos {i+1} ({aa}) on apolar face -> Suggestion: Mutate to L or I.")
            if i + 4 < self.n:
                partner = self.seq[i+4]
                if aa in pos_res and partner not in neg_res:
                    suggestions.append(f"Pos {i+5} ({partner}) near {aa} -> Mutate to E/D for salt bridge.")
                elif aa in neg_res and partner not in pos_res:
                    suggestions.append(f"Pos {i+5} ({partner}) near {aa} -> Mutate to K/R for salt bridge.")
        return suggestions

    def to_dict(self, scale_name):
        return {
            "Scale": scale_name, 
            "Sequence": self.seq, 
            "Length": self.n,
            "uH": self.uh, 
            "uH_z": self.uh_z,
            "Mean_H": self.mean_h,
            "Mean_H_z": self.mean_h_z,
            "Scale_SD": round(self.scale_sd, 3),
            "Vector_Angle": round(self.m_angle, 1), 
            "Hydrophobic_Face": self._get_hydrophobic_face_list(),
            "Net_Charge": self.charge, 
            "Parent_Net_Charge": self.parent_charge,  
            "Boman_Index": self.boman, 
            "Parent_Boman_Index": self.parent_boman,   
            "Selectivity": self.selectivity,
            "Boman_Binding_Flag": self._protein_binding_flag(),
            "Amph_Score": (round(self.amph_score, 3) if self.amph_score is not None else None), 
            "RHI": self.rhi,
            "Pct_NonPolar": self.composition["non_polar_pct"], 
            "Pct_Polar_Gly": self.composition["pol_gly_pct"],
            "Helix_Type": self.geo_name, 
            "Flexibility": self.flexibility, 
            "Hydro_Sector": self.hydro_sector,
            "Snorkeling_Angle": self.snorkeling,
            "Depth_Geo": self.depth_geo, 
            "dG_WimleyWhite": self.dg_ww, 
            "Stability_Pace_dG": self.stability_dg,
            "Stability_Agadir": self.stability_agadir, 
            "Classification": self.classification,
            "Proline_Kink": "Yes" if self.has_kink else "No",
            "Kink_Positions": ",".join(map(str, [p + self.start_pos for p in self.prolines])) if self.has_kink else "N/A"
        }
########################################################
# main and extras
########################################################

def load_resources():
    try:
        with open("scales.json") as f: s = json.load(f)
        with open("parameters.json") as f: p = json.load(f)
        # key inside each scale to solve override for each scale in classification_thresholds (*_by_scale) ---
        for k, v in s.items():
            v['_key'] = k
        return s, p
    except Exception as e:
        print(f"ERROR loading .JSON files: {e}")
        return None, None

def select_menu(data_dict, title, allow_all=False, cli_val=None):
    keys = list(data_dict.keys())

    # If a parameter is put with the flag is not ask un the menu
    if cli_val:
        # a number is converted in the parameter
        if str(cli_val).isdigit():
            idx = int(cli_val) - 1
            if 0 <= idx < len(keys):
                return keys[idx]
            elif allow_all and idx == len(keys):
                return "all"
        return cli_val

    print(f"\n--- {title} ---")
    for i, k in enumerate(keys, 1):
        name = data_dict[k].get('name', k)
        desc = data_dict[k].get('description', '')
        label = f"{name} ({desc})" if desc else name
        print(f"{i}. {label}")
    
    max_opts = len(keys)
    if allow_all:
        max_opts += 1
        print(f"{max_opts}. [ PROCESS ALL SCALES ]")
    
    try:
        ans = input(f"Select option (1-{max_opts}) [1]: ").strip()
        idx = int(ans) - 1 if ans else 0
    except ValueError: 
        idx = 0
    
    if allow_all and idx == len(keys): 
        return "all"
    
    return keys[idx] if 0 <= idx < len(keys) else keys[0]


def parse_input_sources(input_path, output_folder):
    task_queue = []
    extension = os.path.splitext(input_path)[1].lower()
    base_name = os.path.basename(input_path).rsplit('.', 1)[0]
    
    if extension in ['.pdb', '.ent']:
        parser = PDBParser(QUIET=True)
        try:
            # 1. Read HELIX from PDB (example from pdb v3)
            helix_metadata = []
            with open(input_path, 'r') as f:
                for line in f:
                    if line.startswith("HELIX"):
                        try:
                            chain_id  = line[19].strip() or line[31].strip()
                            start_res = int(line[21:25].strip())
                            end_res   = int(line[33:37].strip())
                            if chain_id and start_res and end_res:
                                helix_metadata.append((chain_id, start_res, end_res))
                        except (ValueError, IndexError):
                            continue 

            if not helix_metadata:
                print(f"[!] No se detectaron anotaciones HELIX en {base_name}. Saltando...")
                return []

            # 2. Parse structure and extract secuence for each helix
            structure = parser.get_structure(base_name, input_path)
            model = structure[0]  # 1st model (NMR ensemble -> modelo 0)

            fasta_path = os.path.join(output_folder, f"{base_name}_helices.fasta")
            extracted_tasks = []

            with open(fasta_path, "w") as f_out:
                for (ch_id, start, end) in helix_metadata:
                    if ch_id not in model:
                        print(f"  [!] Cadena '{ch_id}' no encontrada en {base_name}, saltando hélice {start}-{end}")
                        continue

                    chain = model[ch_id]

                    # one loop: filter HETATM y only residues on the range
                    # get_id() -> (hetflag, resseq, icode)
                    # .upper() critic: protein_letters_3to1 for the caital letters("TRP", "ILE"...)
                    seq_list = []
                    for residue in chain:
                        het, resseq, icode = residue.get_id()
                        if het.strip():          # exclude h2o, ligands (HETATM)
                            continue
                        if start <= resseq <= end and is_aa(residue):
                            res_3 = residue.get_resname().strip().upper()
                            one_letter = protein_letters_3to1.get(res_3)
                            if one_letter:
                                seq_list.append(one_letter)

                    sequence = "".join(seq_list).upper()

                    if len(sequence) < 4:
                        print(f"  [!] Helix {base_name} {start}{ch_id}-{end}{ch_id} too short ({len(sequence)} aa), jumping.")
                        continue

                    # name NamePDB_startChain_endChain
                    tag = f"{base_name}_{start}{ch_id}_{end}{ch_id}"
                    f_out.write(f">{tag}\n{sequence}\n")

                    # is_pdb_source=True -> helix without sliding window
                    extracted_tasks.append((tag, sequence, True))

            if extracted_tasks:
                print(f"[+] PDB {base_name}: {len(extracted_tasks)} extracted helices -> {fasta_path}")
            else:
                print(f"[!] PDB {base_name}: no valid helix could be extracted.")

            return extracted_tasks

        except Exception as err:
            print(f"[!] Error processing PDB {input_path}: {err}")
            import traceback; traceback.print_exc()
            return []

    elif extension in ['.fasta', '.faa', '.fa', '.fna']:
        try:
            for record in SeqIO.parse(input_path, "fasta"):
                task_queue.append((record.id, str(record.seq).upper(), False))
            return task_queue
        except Exception as err:
            print(f"[!] Error procesing FASTA {input_path}: {err}")
            return []
            
    return []


def run_reliability_audit(results_df, parameters, scales=None):
    settings = parameters.get('consensus_settings', {})
    thresholds = settings.get('thresholds', {})
    default_limit = thresholds.get('default', 0.32)
    k = settings.get('sigmoid_k', 6.0)
    weights = settings.get('weights', {})

    audit_data = []
    # Results grouped by the unique sequence identifier
    for entry_id, group in results_df.groupby('Parent_Protein'):
        total_votes = 0.0
        total_weight = 0.0
        active_scales = group['Scale'].unique()

        for scale_name in active_scales:
            sub = group[group['Scale'] == scale_name]

            if 'uH_z' in sub.columns:
                peak_z = sub['uH_z'].max()
            else:
                peak_uh = sub['uH'].max()
                sd = 1.0
                if 'Scale_SD' in sub.columns:
                    sd = sub['Scale_SD'].iloc[0] or 1.0
                peak_z = peak_uh / sd

            limit = thresholds.get(scale_name, default_limit)
            w = weights.get(scale_name, 1.0)

            # SOFT VOTING (0,1)
            vote = 1.0 / (1.0 + math.exp(-k * (peak_z - limit)))
            total_votes += w * vote
            total_weight += w

        confidence = round(total_votes / total_weight, 2) if total_weight else 0.0

        hard = []
        for scale_name in active_scales:
            sub = group[group['Scale'] == scale_name]
            if 'uH_z' in sub.columns:
                pz = sub['uH_z'].max()
            else:
                sd = sub['Scale_SD'].iloc[0] if 'Scale_SD' in sub.columns else 1.0
                pz = sub['uH'].max() / (sd or 1.0)
            hard.append(1 if pz > thresholds.get(scale_name, default_limit) else 0)
        frac = sum(hard) / len(hard) if hard else 0.0
        agreement = round(max(frac, 1.0 - frac), 2)

        audit_data.append({
            "Parent_Protein": entry_id,
            "Amphi_Consensus_Score": confidence,   # confidence: how far from threshold
            "Scale_Agreement": agreement,          # robustez: how much the scales agree
            "Scales_Positive": f"{sum(hard)}/{len(hard)}"
        })

    return pd.DataFrame(audit_data)

#parallel execution
def process_protein_task(task_tuple, scales, params, s_keys, p_key, b_key, ph, g_data, user_dpi, output_folder):
    record_id, sequence, is_pdb_source = task_tuple
    # Clean ID for folder naming
    safe_id = record_id.replace("|", "_").replace("/", "_").replace(" ", "_")
    prot_dir = os.path.join(output_folder, safe_id)
    os.makedirs(prot_dir, exist_ok=True)

    local_batch = []
    # Stores best Helix object per scale, used to write the reports after the loop
    best_per_scale = {}

    # Output paths
    mut_path = os.path.join(prot_dir, f"{safe_id}_mutation_diagnosis.txt")
    log_path = os.path.join(prot_dir, f"{safe_id}_windows_log.txt")  # FASTA only

    # Windows log: only meaningful for FASTA (sliding window produces many candidates).
    # For PDB the helix is already pre-segmented, there are no windows to log.
    f_log = open(log_path, "w") if not is_pdb_source else None
    if f_log:
        f_log.write("Scale\tWindow_Size\tStart_Pos\tSequence\tuH\tCharge\tRHI\tClassification\tCalibrated\n")

    for sk in s_keys:
        windows = []

        if is_pdb_source:
            # Analyze the whole sequence as a single unit
            h = Helix(sequence, safe_id, scales[sk], params,
                      pka_key=p_key, boman_key=b_key, ph=ph,
                      angle=g_data[0], rise=g_data[1], geo_name=g_data[2],
                      start_pos=1,
                      all_scales=scales)   # amph_model evaluation with the scale
            windows.append(h)
        else:
            if len(sequence) < CAL_MIN:
                if sk == s_keys[0]:   # alert only once per sequence, not per scale
                    print(f"[!] {safe_id}: {len(sequence)} aa < calibrated window ({CAL_MIN}). "
                          f"full sequence analyzed. calibrate.py do the same"
                          f"with the short peptides of the benchmark, so the score its valid "
                          f"being comparable;only have into account that the uH aises from less "
                          f"residues and produce more noise(Below_Min_Window = True).",
                          flush=True)
                h = Helix(sequence, safe_id, scales[sk], params,
                          pka_key=p_key, boman_key=b_key, ph=ph,
                          angle=g_data[0], rise=g_data[1], geo_name=g_data[2],
                          start_pos=1,
                          parent_seq=sequence,
                          all_scales=scales)
                windows.append(h)
                if f_log:
                    f_log.write(
                        f"{sk}\t{len(sequence)}\t{h.start_pos}\t{h.seq}\t"
                        f"{h.uh}\t{h.charge}\t{h.rhi}\t{h.classification}\tTrue\n"
                    )
            else:
                for w_size in range(SCAN_MIN, SCAN_MAX + 1):
                    if w_size > len(sequence):
                        break
                    calibrated = (CAL_MIN <= w_size <= CAL_MAX)
                    for start in range(len(sequence) - w_size + 1):
                        sub_seq = sequence[start : start + w_size]
                        h = Helix(sub_seq, safe_id, scales[sk], params,
                                  pka_key=p_key, boman_key=b_key, ph=ph,
                                  angle=g_data[0], rise=g_data[1], geo_name=g_data[2],
                                  start_pos=start + 1,
                                  parent_seq=sequence,   # charge/Boman of the full peptide
                                  all_scales=scales)     # evaluation of amph_model with the scale
                        if calibrated:
                            windows.append(h)          # choose the better one
                        f_log.write(
                            f"{sk}\t{w_size}\t{h.start_pos}\t{h.seq}\t"
                            f"{h.uh}\t{h.charge}\t{h.rhi}\t{h.classification}\t"
                            f"{calibrated}\n"
                        )

        # Sort by amphipathicity and keep the best window
        windows.sort(key=lambda x: x.uh, reverse=True)

        if windows:
            best_helix = windows[0]
            best_per_scale[sk] = best_helix

            result_row = best_helix.to_dict(sk)
            result_row["Parent_Protein"] = safe_id
            result_row["Window_Start"] = best_helix.start_pos
            n_helix = len(best_helix.seq)
            result_row["Below_Min_Window"] = (n_helix < CAL_MIN)
            result_row["Short_Helix"] = (n_helix < SHORT_HELIX_MIN)
            if n_helix < SHORT_HELIX_MIN:
                result_row["Amph_Score"] = None
                result_row["Classification"] = "Undetermined (helix too short)"
            local_batch.append(result_row)

            # Generate visual outputs
            prefix = os.path.join(prot_dir, f"{sk}_{best_helix.geo_name}")
            best_helix.plot_radar(f"{prefix}_radar.svg", sk, dpi=user_dpi)
            best_helix.plot_wheel(f"{prefix}_wheel_detailed.svg", sk, dpi=user_dpi, scheme="detailed")
            best_helix.plot_wheel(f"{prefix}_wheel_hydro.svg", sk, dpi=user_dpi, scheme="hydro")

            # Export coordinates for external viewers
            with open(f"{prefix}.pdb", "w") as f_out:
                f_out.write(best_helix.get_pdb_string())

    if f_log:
        f_log.close()


#Factor de discriminacion D (formula de HeliQuest; Gautier et al. 2008)
    fp_scale = scales.get('fauchere_pliska')
    if fp_scale is not None and len(sequence) >= SHORT_HELIX_MIN:
        # window of maximal uH maximo in Fauchere-Pliska (same selection than in the classification)
        if 'fauchere_pliska' in best_per_scale:
            fp = best_per_scale['fauchere_pliska']
        elif is_pdb_source or len(sequence) < CAL_MIN:
            fp = Helix(sequence, safe_id, fp_scale, params, pka_key=p_key,
                       boman_key=b_key, ph=ph, angle=g_data[0], rise=g_data[1],
                       geo_name=g_data[2], start_pos=1,
                       parent_seq=(None if is_pdb_source else sequence),
                       all_scales=scales)
        else:
            cands = [Helix(sequence[i:i+w], safe_id, fp_scale, params, pka_key=p_key,
                           boman_key=b_key, ph=ph, angle=g_data[0], rise=g_data[1],
                           geo_name=g_data[2], start_pos=i+1, parent_seq=sequence,
                           all_scales=scales)
                     for w in range(CAL_MIN, CAL_MAX+1) if w <= len(sequence)
                     for i in range(len(sequence)-w+1)]
            fp = max(cands, key=lambda h: h.uh)

        z_fp = fp.charge
        D = round(0.944 * fp.uh + 0.33 * z_fp, 3)
        if D >= 1.34:
            D_cls = "Lipid-binding (D>=1.34)"
        elif D >= 0.68:
            D_cls = "Possible lipid-binding (0.68<=D<1.34)"
        else:
            D_cls = "Not lipid-binding (D<0.68)"
    else:
        D, D_cls = None, "Undetermined (helix too short)"
    for row in local_batch:
        if row.get("Scale") == "fauchere_pliska":
            row["Factor_D"] = D
            row["Factor_D_class"] = D_cls
        else:
            row["Factor_D"] = None
            row["Factor_D_class"] = None

    with open(mut_path, "w") as f_mut:
        f_mut.write(f"HEOLIX DIAGNOSIS: {safe_id}\n" + "=" * 40 + "\n")
        for sk, best_h in best_per_scale.items():
            f_mut.write(f"\nScale {sk}: {best_h.seq} (Pos: {best_h.start_pos})\n")
            suggestions = best_h.suggest_mutations()
            if suggestions:
                for m in suggestions:
                    f_mut.write(f"  - {m}\n")
            else:
                f_mut.write("  - No mutation suggestions for this window.\n")

    return local_batch

#####################################################
###########PROGRAMA PRINCIPAL #######################
#####################################################
def main():
    global SCAN_MIN, SCAN_MAX, CAL_MIN, CAL_MAX
    # Argument Configuration allow flag in command line
    parser = argparse.ArgumentParser(description="Heolix: High-Performance Helical Analysis Pipeline")
    parser.add_argument("--input", help="Path to input file, directory or pattern (e.g. data/*.pdb)")
    parser.add_argument("--out", help="Directory for output results")
    parser.add_argument("--scale", help="Hydrophobicity scale key")
    parser.add_argument("--pka", help="pKa scale key")
    parser.add_argument("--boman", help="Boman scale key")
    parser.add_argument("--geo", help="Geometry key (1, 2, or 3)")
    parser.add_argument("--ph", type=float, help="pH value")
    parser.add_argument("--dpi", type=int, help="DPI resolution")
    parser.add_argument("--cores", type=int, help="Number of CPU cores to use")
    parser.add_argument("--wmin", type=int, default=SCAN_MIN,
                        help=f"MIN size of sliding window (default {SCAN_MIN}). "
                             "It should match with calibrate.py or with the classification "
                             "it becomes uncalibrated.")
    parser.add_argument("--wmax", type=int, default=SCAN_MAX,
                        help=f"MAX of the sliding window (default {SCAN_MAX}). "
                             "wmin=wmax => fixed size. A fixed range (p.ej. 14-26) look for larger windows"
                             "but the max of uH over different sizes remains inflated.")
    args = parser.parse_args()

    # load system resources
    scales, params = load_resources()
    if not scales: 
        return

    # path and Batch Input Handling
    # If no input is provided via comand line, it displays the menu for choosing the parameters
    input_query = args.input or input("Enter input path, directory or pattern: ").strip()
    # If it is a folder it add the *, to make glob function
    if os.path.isdir(input_query):
        files = glob.glob(os.path.join(input_query, "*"))
    else:
        files = glob.glob(input_query)
    
    if not files:
        print(f"[!] Error: No files found for '{input_query}'")
        return
    
    if not files:
        print(f"[!] Error: No files found for pattern '{input_query}'")
        return
    
    # Setup output workspace
    # If does not come from --out, it will be asked in the iterative menu (just after the
    # input and before the selection of the scales). Enter usese default
    default_out = "heolix_batch_results"
    if args.out:
        output_folder = args.out
    else:
        entered = input(f"Enter output directory [default: {default_out}]: ").strip()
        # remove quotes if the user pasted a route with quotes
        entered = entered.strip('"').strip("'")
        output_folder = entered or default_out
    if not os.path.exists(output_folder):
        os.makedirs(output_folder)
    print(f">>> Output directory: {output_folder}")

    # interactive parameter to call the menu
    s_key = select_menu(scales, "Hydrophobicity Scale", allow_all=True, cli_val=args.scale)
    p_key = select_menu(params['pka_scales'], "pKa Scale", cli_val=args.pka)
    b_key = select_menu(params['boman_scales'], "Boman Index Scale", cli_val=args.boman)
    g_key = select_menu(params['helix_types'], "Helix Geometry", cli_val=args.geo)
    geo_info = params['helix_types'][g_key]
    g_data = (geo_info['angle'], geo_info['rise'], geo_info['name'])

    params = resolve_geometry_params(params, g_key)

    if args.wmin is not None:
        SCAN_MIN = args.wmin
    if args.wmax is not None:
        SCAN_MAX = args.wmax
    if SCAN_MIN > SCAN_MAX:
        sys.exit(f"[X] --wmin ({SCAN_MIN}) cannot be more  --wmax ({SCAN_MAX}).")

    _calw = params.get('consensus_settings', {}).get('_calibrated_on', {}).get('window')
    if _calw:
        CAL_MIN, CAL_MAX = int(_calw[0]), int(_calw[-1])
    else:
        print(f"[!] parameters.json do not declare _calibrated_on.window. "
              f"Assumes a calibrated window [{CAL_MIN},{CAL_MAX}].", flush=True)

    if not (SCAN_MIN <= CAL_MIN and CAL_MAX <= SCAN_MAX):
        print(f"[!] The scan [{SCAN_MIN},{SCAN_MAX}] does not cover the calibrated window "
              f"[{CAL_MIN},{CAL_MAX}]. The scan is increased to include the window.", flush=True)
        SCAN_MIN, SCAN_MAX = min(SCAN_MIN, CAL_MIN), max(SCAN_MAX, CAL_MAX)

    print(f">>> Windows: exploration [{SCAN_MIN},{SCAN_MAX}] (log complete)  |  "
          f"decision [{CAL_MIN},{CAL_MAX}] (calibrated).", flush=True)
    ph = args.ph or float(input("Environmental pH (default 7.4): ") or 7.4)
    user_dpi = args.dpi or int(input("Image resolution (DPI) [150]: ") or 150)

    # cpu core (how many cores are present and how many to use)
    logical_cores = multiprocessing.cpu_count()
    active_cores = args.cores if args.cores else max(1, logical_cores - 1)

    # All sequences from all detected files (PDB and FASTA)
    master_task_list = []
    for f in files:
        tasks= parse_input_sources(f,output_folder)
        master_task_list.extend(tasks)
    
    total_entries = len(master_task_list)
    s_keys = list(scales.keys()) if s_key == "all" else [s_key]

    # GENERATE DETAILED RUN METADATA
    metadata_path = os.path.join(output_folder, "analysis_metadata.txt")
    with open(metadata_path, "w") as f_meta:
        f_meta.write(f"HEOLIX ANALYSIS LOG - {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        f_meta.write("="*60 + "\n")
        f_meta.write(f"Input Query:      {os.path.abspath(input_query) if os.path.exists(input_query) else input_query}\n")
        f_meta.write(f"Total Targets:    {total_entries}\n")
        f_meta.write(f"Hydrophobicity:   {s_key}\n")
        f_meta.write(f"pKa Scale:        {params['pka_scales'][p_key]['name']}\n")
        f_meta.write(f"Boman Scale:      {params['boman_scales'][b_key]['name']}\n")
        f_meta.write(f"Helix Geometry:   {g_data[2]} ({g_data[0]}°, {g_data[1]}A)\n")
        _cal = params.get('consensus_settings', {}).get('_calibrated_on', {})
        f_meta.write(f"Calibration:      angle={_cal.get('angle', 'n/a')}  "
                     f"window={_cal.get('window', 'n/a')}  "
                     f"{'GEOMETRY-SPECIFIC' if 'geometry_calibrations' in params and g_key in params.get('geometry_calibrations', {}) else 'top-level (alpha)'}\n")
        f_meta.write(f"Environment pH:   {ph}\n")
        f_meta.write(f"Image Quality:    {user_dpi} DPI\n")
        f_meta.write(f"Execution Cores:  {active_cores} (out of {logical_cores} available)\n")
        f_meta.write("="*60 + "\n")

    print(f"\n>>> Heolix engine starting on {active_cores} cores...")
    print(f">>> Total sequences/chains to process: {total_entries}")
    print(f">>> Full run metadata saved at: {metadata_path}")

    # parallel execution
    worker_func = partial(process_protein_task, 
                          scales=scales, params=params, s_keys=s_keys, 
                          p_key=p_key, b_key=b_key, ph=ph, 
                          g_data=g_data, user_dpi=user_dpi, 
                          output_folder=output_folder)

    with multiprocessing.Pool(processes=active_cores) as pool:
        results_list = pool.map(worker_func, master_task_list)

    # master report .csv
    flattened_results = [item for sublist in results_list for item in sublist]
    if flattened_results:
        df = pd.DataFrame(flattened_results)
        
        # Multi-Scale Consensus Audit if 'all' scales were analyzed
        if s_key == "all":
            print(">>> Computing Multi-Scale Consensus Audit...")
            audit_df = run_reliability_audit(df, params)
            df = df.merge(audit_df, on="Parent_Protein", how="left")
        
        # Final organization and export
        report_path = os.path.join(output_folder, "heolix_master_report.csv")
        df.to_csv(report_path, index=False)
        print(f"\n>>> Analysis complete. Master report: {report_path}")

    print(f">>> All results are stored in: '{output_folder}'")

if __name__ == "__main__":
    main()
