import tkinter as tk
from tkinter import ttk, scrolledtext, messagebox
import re
from Bio.Seq import Seq
from Bio.Restriction import AllEnzymes, RestrictionBatch
from Bio.SeqUtils import MeltingTemp as mt

# ==========================================
# 1. 데이터 및 유틸리티 (Data & Utils)
# ==========================================

MY_LAB_ENZYMES_RAW = """
SapI, SphI-HF, BglII, BspM1, Bstx1, NotI-HF, SacII, DpnI, ClaI, SfiI, MmeI, EcoRI, StuI, 
BlpI, BsrGI, BtsI-v2, MscI, BbvCI, BmgBI, BspMI, HinCII, XhoI, XcmI, PshAI, PmeI, HpaI, 
PsiI-v2, SrfI, AleI, SphI, AgeI-HF, NdeI, SpeI-HF, BbsI-HF, EcoRV-HF, MluI-HF, XbaI, 
SbfI-HF, SacI-HF, PacI, AflII, SmaI, SalI-HF, Esp3I, BstBI, NcoI-HF, AscI, XmaI, BsoBI, 
NsiI-HF, BamHI-HF, KpnI-HF, BsmBI-V2, PspXI, BsiWI-HF, BsaI-HF, NheI-HF, BsgI, SnaBI, 
PvuI-Hf, HindIII-HF, BstXI
"""

def get_clean_enzyme_list():
    names = re.split(r'[,\n\s]+', MY_LAB_ENZYMES_RAW)
    valid = []
    seen = set()
    for n in names:
        if not n: continue
        clean = n.split('-')[0].split('_')[0].upper().replace("BSTX1", "BSTXI").replace("BSPM1", "BSPMI")
        if clean in seen: continue
        for e in AllEnzymes:
            if str(e).upper() == clean:
                valid.append(e)
                seen.add(clean)
                break
    return valid

def get_enzyme_overhang_info(enz_name):
    if not enz_name: return (False, 0, "PCR/Blunt")
    tgt = None
    clean_name = enz_name.split('-')[0].split('_')[0].upper()
    for e in AllEnzymes:
        if str(e).upper() == clean_name:
            tgt = e
            break
    if not tgt: return (False, 0, "Unknown")
    ovhg = tgt.ovhg
    if ovhg == 0:
        return (False, 0, "Blunt End")
    else:
        direction = "3'" if ovhg > 0 else "5'"
        return (True, abs(ovhg), f"Sticky ({direction} Overhang)")

def get_subseq(seq, start, end):
    """1-based circular slicing"""
    v_len = len(seq)
    s = (start - 1) % v_len
    e = (end - 1) % v_len
    if start == end: return seq[s]
    if start <= end:
        return seq[s:end]
    else:
        return seq[s:] + seq[:end]

def get_distance_circular(p1, p2, length, direction="forward"):
    if p1 == p2: return 0
    if p2 > p1: dist = p2 - p1
    else: dist = (length - p1) + p2
    if direction == "forward": return dist
    return min(dist, length - dist)

def find_location_in_final(final_seq, fragment_seq):
    v_len = len(final_seq)
    doubled = final_seq + final_seq
    idx = doubled.find(fragment_seq)
    if idx != -1:
        s = idx + 1
        e = s + len(fragment_seq) - 1
        if s > v_len: s = ((s - 1) % v_len) + 1
        if e > v_len: e = ((e - 1) % v_len) + 1
        return s, e, 1
    rc_frag = fragment_seq.reverse_complement()
    idx_rc = doubled.find(rc_frag)
    if idx_rc != -1:
        s = idx_rc + 1
        e = s + len(fragment_seq) - 1
        if s > v_len: s = ((s - 1) % v_len) + 1
        if e > v_len: e = ((e - 1) % v_len) + 1
        return s, e, -1
    return None, None, None

# ==========================================
# 2. 핵심 분석 로직 (Core Logic)
# ==========================================

def analyze_source_fragment(v_seq, k_seq, enzymes, method):
    v_len = len(v_seq)
    k_len = len(k_seq)
    
    # Locate Keep Sequence
    dbl = v_seq + v_seq
    s_idx = dbl.find(k_seq)
    strand = 1
    if s_idx == -1:
        s_idx = dbl.find(k_seq.reverse_complement())
        strand = -1
        
    if s_idx == -1: return {"error": "Keep sequence not found in source"}, None
    
    k_start = s_idx + 1
    k_end = k_start + k_len - 1
    if k_start > v_len: k_start -= v_len
    if k_end > v_len: k_end -= v_len
    
    # --- PCR MODE ---
    if method == "PCR":
        extracted = get_subseq(v_seq, k_start, k_end)
        if strand == -1: extracted = extracted.reverse_complement()
        # [FIX]: Changed 'size' to 'phy_size' to match RE output structure
        return {
            "type": "PCR", "phy_size": len(extracted), 
            "l_site": None, "r_site": None,
            "enz_l": None, "enz_r": None,
            "all_bands": [len(extracted)] # Amplicon size only
        }, extracted

    # --- RE MODE ---
    rb = RestrictionBatch(enzymes)
    analysis = rb.search(v_seq, linear=False) 
    
    def get_tip_len(site, anchor, is_start=True):
        if is_start: return get_distance_circular(k_start, site, v_len)
        else: return get_distance_circular(site, k_end, v_len)

    def is_in_zone(site, is_left_zone):
        if is_left_zone:
            dist = get_distance_circular(k_start, site, v_len)
            return 0 < dist <= 400
        else:
            dist = get_distance_circular(site, k_end, v_len)
            return 0 < dist <= 400
            
    one_cutters = [] 
    two_cutters = [] 
    multi_cutters = [] 
    
    for enz, sites in analysis.items():
        n = len(sites)
        if n == 1: one_cutters.append((enz, sites[0]))
        elif n == 2: two_cutters.append((enz, sites))
        elif n >= 3: multi_cutters.append((enz, sites))

    # Function to get bands from specific enzymes
    def get_bands_for_enzymes(enz_list):
        sites = []
        # clean names
        targets = [str(e) for e in enz_list]
        for e, s_list in analysis.items():
            if str(e) in targets:
                sites.extend(s_list)
        
        if not sites: return [v_len]
        sites = sorted(list(set(sites)))
        bands = []
        for i in range(len(sites)-1):
            bands.append(sites[i+1] - sites[i])
        # Wrap around
        bands.append((v_len - sites[-1]) + sites[0])
        return sorted(bands, reverse=True)

    # Priority 1: Single Enzyme Dual-Cut
    p1_candidates = []
    for enz, sites in two_cutters:
        s1, s2 = sites[0], sites[1]
        if is_in_zone(s1, True) and is_in_zone(s2, False):
            tip_l = get_tip_len(s1, k_start, True)
            tip_r = get_tip_len(s2, k_end, False)
            p1_candidates.append({
                "enzymes": [enz], "l_site": s1, "r_site": s2,
                "tip_l": tip_l, "tip_r": tip_r, "total_loss": tip_l + tip_r
            })
        elif is_in_zone(s2, True) and is_in_zone(s1, False):
            tip_l = get_tip_len(s2, k_start, True)
            tip_r = get_tip_len(s1, k_end, False)
            p1_candidates.append({
                "enzymes": [enz], "l_site": s2, "r_site": s1,
                "tip_l": tip_l, "tip_r": tip_r, "total_loss": tip_l + tip_r
            })
            
    if p1_candidates:
        p1_candidates.sort(key=lambda x: x["total_loss"])
        best = p1_candidates[0]
        l_site, r_site = best["l_site"], best["r_site"]
        extracted = get_subseq(v_seq, l_site, r_site)
        left_tip_seq = get_subseq(v_seq, k_start, l_site)
        right_tip_seq = get_subseq(v_seq, r_site, k_end)
        
        return {
            "type": "RE", "subtype": "P1 (1 Enz, 2 Cuts)",
            "enzymes": str(best["enzymes"][0]),
            "enz_l": str(best["enzymes"][0]), "enz_r": str(best["enzymes"][0]),
            "l_site": l_site, "r_site": r_site,
            "tip_l_len": best["tip_l"], "tip_r_len": best["tip_r"],
            "tip_l_seq": str(left_tip_seq), "tip_r_seq": str(right_tip_seq),
            "phy_size": len(extracted),
            "all_bands": get_bands_for_enzymes(best["enzymes"])
        }, extracted

    # Priority 2: Two Unique Cutters
    l_cands = [] 
    r_cands = []
    for enz, site in one_cutters:
        if is_in_zone(site, True):
            l_cands.append((enz, site, get_tip_len(site, k_start, True)))
        if is_in_zone(site, False):
            r_cands.append((enz, site, get_tip_len(site, k_end, False)))
            
    p2_candidates = []
    for l_e, l_s, l_len in l_cands:
        for r_e, r_s, r_len in r_cands:
            if l_e == r_e: continue 
            p2_candidates.append({
                "enz_l": l_e, "enz_r": r_e,
                "l_site": l_s, "r_site": r_s,
                "tip_l": l_len, "tip_r": r_len, "total_loss": l_len + r_len
            })
            
    if p2_candidates:
        p2_candidates.sort(key=lambda x: x["total_loss"])
        best = p2_candidates[0]
        l_site, r_site = best["l_site"], best["r_site"]
        extracted = get_subseq(v_seq, l_site, r_site)
        left_tip_seq = get_subseq(v_seq, k_start, l_site)
        right_tip_seq = get_subseq(v_seq, r_site, k_end)
        
        return {
            "type": "RE", "subtype": "P2 (2 Unique Cutters)",
            "enzymes": f"{best['enz_l']} & {best['enz_r']}",
            "enz_l": str(best["enz_l"]), "enz_r": str(best["enz_r"]),
            "l_site": l_site, "r_site": r_site,
            "tip_l_len": best["tip_l"], "tip_r_len": best["tip_r"],
            "tip_l_seq": str(left_tip_seq), "tip_r_seq": str(right_tip_seq),
            "phy_size": len(extracted),
            "all_bands": get_bands_for_enzymes([best['enz_l'], best['enz_r']])
        }, extracted

    # Priority 3: Multi-Cuts Allowed
    p3_candidates = []
    all_L_sites = []
    all_R_sites = []
    for enz, sites in analysis.items():
        for s in sites:
            if is_in_zone(s, True): all_L_sites.append((enz, s))
            if is_in_zone(s, False): all_R_sites.append((enz, s))
                
    for enz_l, s_l in all_L_sites:
        for enz_r, s_r in all_R_sites:
            def is_in_body(site):
                dist_site = get_distance_circular(s_l, site, v_len)
                dist_body = get_distance_circular(s_l, s_r, v_len)
                return 0 < dist_site < dist_body
            
            sites_to_check = set(analysis[enz_l] + analysis[enz_r])
            body_safe = True
            for check_s in sites_to_check:
                if check_s == s_l or check_s == s_r: continue
                if is_in_body(check_s):
                    body_safe = False
                    break
            
            if body_safe:
                tip_l = get_tip_len(s_l, k_start, True)
                tip_r = get_tip_len(s_r, k_end, False)
                enz_str = str(enz_l) if enz_l == enz_r else f"{enz_l} & {enz_r}"
                p3_candidates.append({
                    "enzymes": enz_str,
                    "enz_l": str(enz_l), "enz_r": str(enz_r),
                    "l_site": s_l, "r_site": s_r,
                    "tip_l": tip_l, "tip_r": tip_r, 
                    "total_loss": tip_l + tip_r
                })

    if p3_candidates:
        p3_candidates.sort(key=lambda x: x["total_loss"])
        best = p3_candidates[0]
        l_site, r_site = best["l_site"], best["r_site"]
        extracted = get_subseq(v_seq, l_site, r_site)
        left_tip_seq = get_subseq(v_seq, k_start, l_site)
        right_tip_seq = get_subseq(v_seq, r_site, k_end)
        
        # Parse enzymes for band calc
        enz_list_obj = []
        if "&" in best["enzymes"]:
             for en in [best['enz_l'], best['enz_r']]:
                 for e_obj in enzymes:
                     if str(e_obj) == en:
                         enz_list_obj.append(e_obj)
                         break
        else:
            for e_obj in enzymes:
                 if str(e_obj) == best["enzymes"]:
                     enz_list_obj.append(e_obj)
                     break

        return {
            "type": "RE", "subtype": "P3 (Multi-Cut, Body Intact)",
            "enzymes": best["enzymes"],
            "enz_l": best["enz_l"], "enz_r": best["enz_r"],
            "l_site": l_site, "r_site": r_site,
            "tip_l_len": best["tip_l"], "tip_r_len": best["tip_r"],
            "tip_l_seq": str(left_tip_seq), "tip_r_seq": str(right_tip_seq),
            "phy_size": len(extracted),
            "all_bands": get_bands_for_enzymes(list(set(enz_list_obj)))
        }, extracted

    return {"error": "No suitable enzymes found within 400bp of termini."}, None

# ==========================================
# 3. GUI 클래스 (GUI Application)
# ==========================================

class AutoGapApp:
    def __init__(self, root):
        self.root = root
        self.root.title("🧬 HK_Nebuilder v14.0: Extraction & Patch")
        self.root.geometry("1400x950")
        
        self.sources = [] 
        
        pane = ttk.PanedWindow(root, orient=tk.HORIZONTAL)
        pane.pack(fill=tk.BOTH, expand=True, padx=10, pady=10)
        
        left_frame = ttk.Frame(pane)
        pane.add(left_frame, weight=4)
        canvas = tk.Canvas(left_frame)
        scroll = ttk.Scrollbar(left_frame, orient="vertical", command=canvas.yview)
        self.in_frame = ttk.Frame(canvas)
        self.in_frame.bind("<Configure>", lambda e: canvas.configure(scrollregion=canvas.bbox("all")))
        canvas.create_window((0,0), window=self.in_frame, anchor="nw")
        canvas.configure(yscrollcommand=scroll.set)
        canvas.pack(side="left", fill="both", expand=True)
        scroll.pack(side="right", fill="y")
        
        right_frame = ttk.LabelFrame(pane, text=" Final Report ", padding=10)
        pane.add(right_frame, weight=5)
        self.txt = scrolledtext.ScrolledText(right_frame, state='disabled', font=("Consolas", 10))
        self.txt.pack(fill="both", expand=True)
        
        final_grp = ttk.LabelFrame(self.in_frame, text=" [Reference] Final Vector ", padding=10)
        final_grp.pack(fill="x", padx=5, pady=5)
        
        # Added Final Name Entry
        row_f = ttk.Frame(final_grp)
        row_f.pack(fill="x", pady=2)
        ttk.Label(row_f, text="Final Name (ex: ELS1004):").pack(side="left")
        self.final_name_ent = ttk.Entry(row_f, width=20)
        self.final_name_ent.pack(side="left", padx=5)

        ttk.Label(final_grp, text="Final Sequence:").pack(anchor="w", pady=(5,0))
        self.final_txt = scrolledtext.ScrolledText(final_grp, height=5, width=60)
        self.final_txt.pack(fill="x")
        
        for i in range(1, 3):
            self.create_slot(i)
            
        btn = ttk.Button(self.in_frame, text="🚀 Analyze & Generate Report", command=self.run_logic)
        btn.pack(fill="x", padx=5, pady=20, ipady=5)
        
    def create_slot(self, i):
        grp = ttk.LabelFrame(self.in_frame, text=f" Source Fragment #{i} ", padding=10)
        grp.pack(fill="x", padx=5, pady=5)
        
        row1 = ttk.Frame(grp)
        row1.pack(fill="x")
        ttk.Label(row1, text="Name:").pack(side="left")
        name_ent = ttk.Entry(row1, width=20)
        name_ent.pack(side="left", padx=5)
        
        ttk.Label(row1, text="Method:").pack(side="left", padx=10)
        method_var = tk.StringVar(value="PCR")
        ttk.Radiobutton(row1, text="PCR", variable=method_var, value="PCR").pack(side="left")
        ttk.Radiobutton(row1, text="RE", variable=method_var, value="RE").pack(side="left")
        
        self.sources.append({
            "name": name_ent, "method": method_var, 
            "seq": None, "keep": None 
        })
        
        ttk.Label(grp, text="Source Sequence:").pack(anchor="w")
        seq_txt = scrolledtext.ScrolledText(grp, height=3, width=60)
        seq_txt.pack(fill="x")
        ttk.Label(grp, text="Region to Keep:").pack(anchor="w")
        keep_txt = scrolledtext.ScrolledText(grp, height=3, width=60)
        keep_txt.pack(fill="x")
        
        self.sources[-1]["seq"] = seq_txt
        self.sources[-1]["keep"] = keep_txt

    def log(self, t):
        self.txt.config(state='normal')
        self.txt.insert(tk.END, t+"\n")
        self.txt.see(tk.END)
        self.txt.config(state='disabled')
        
    def cls(self):
        self.txt.config(state='normal')
        self.txt.delete(1.0, tk.END)
        self.txt.config(state='disabled')

    def run_logic(self):
        self.cls()
        enzymes = get_clean_enzyme_list()
        
        # Get Final Name ID
        f_name_raw = self.final_name_ent.get().strip()
        if not f_name_raw:
             messagebox.showerror("Error", "Final Vector Name is required (e.g., ELS1004)!")
             return
        # Extract numbers for Primer ID
        f_id_digits = ''.join(filter(str.isdigit, f_name_raw))
        if not f_id_digits: f_id_digits = "Vec" # Fallback
        
        final_str = self.final_txt.get("1.0", tk.END).strip()
        if not final_str:
            messagebox.showerror("Error", "Final Vector Sequence is required!")
            return
        final_seq = Seq(''.join(filter(str.isalpha, final_str)).upper())
        f_len = len(final_seq)
        
        mapped_frags = []
        
        # 1. Individual Fragment Analysis & Mapping
        for i, src in enumerate(self.sources):
            name = src["name"].get().strip() or f"Frag{i+1}"
            method = src["method"].get()
            v_str = src["seq"].get("1.0", tk.END).strip()
            k_str = src["keep"].get("1.0", tk.END).strip()
            
            if not v_str or not k_str: continue
            v_seq = Seq(''.join(filter(str.isalpha, v_str)).upper())
            k_seq = Seq(''.join(filter(str.isalpha, k_str)).upper())
            
            info, extracted = analyze_source_fragment(v_seq, k_seq, enzymes, method)
            if "error" in info:
                self.log(f"❌ Error in {name}: {info['error']}")
                return
            
            start, end, strand = find_location_in_final(final_seq, extracted)
            
            if not start:
                self.log(f"❌ Error: Could not find physical sequence of '{name}' in Final Vector.")
                return
            
            mapped_frags.append({
                "name": name, "method": method, "info": info,
                "start": start, "end": end, "strand": strand,
                "phy_seq": extracted
            })
            
        if len(mapped_frags) != 2:
            self.log("⚠️ Please input exactly 2 Fragments for Gap Calculation.")
            return
            
        # 2. Sort by Position in Final Vector
        mapped_frags.sort(key=lambda x: x["start"])
        f1 = mapped_frags[0]
        f2 = mapped_frags[1]

        # =========================================
        # Report Preparation Data Structs
        # =========================================
        summary_lines = []
        detail_logs = []
        
        # Helper: Global Primer Counter
        primer_counter = 1

        def get_next_pair_ids():
            nonlocal primer_counter
            id1 = f"{f_id_digits}-{primer_counter}"
            id2 = f"{f_id_digits}-{primer_counter+1}"
            primer_counter += 2
            return id1, id2

        # Helper: Generic Binding Optimization (Used for Source PCR & Gap PCR)
        def optimize_bind_generic(template, direction="Fwd", gap_mode=False):
            # For Source PCR: Simple amplification of the template ends.
            # For Gap PCR (Amplicon): Strict Length/Tm constraints with tails.
            
            # This function logic is adapted to serve as a general binder finder.
            # Here we use the logic consistent with previous Gap PCR logic for Gap mode,
            # and simple end-binding for Source PCR mode.
            
            # Simple logic for Source PCR (Just amplifying the region):
            if not gap_mode:
                # Just find a good primer at the end (20-30bp)
                limit = min(30, len(template))
                candidates = []
                for length in range(limit, 18, -1):
                    if direction == "Fwd": cand = template[:length]
                    else: cand = template[-length:] # Bottom strand bind logic handled by caller RC
                    
                    tm_val = mt.Tm_NN(cand)
                    if 58.0 <= tm_val <= 65.0: # Standard PCR Tm
                        return cand, tm_val, length, "Optimal"
                    candidates.append((cand, tm_val, length))
                if candidates:
                    candidates.sort(key=lambda x: abs(x[1] - 62.0))
                    return candidates[0][0], candidates[0][1], candidates[0][2], "Fallback"
                return str(template[:20]), 0, 20, "Fail"
            
            # Logic for Gap Amplicon (Strict constraints)
            else:
                tail_len = 15
                min_bind = 19
                max_bind = 32
                if len(template) < min_bind: return str(template), 0, 0, "Too Short"
                search_limit = min(max_bind, len(template))
                candidates = []
                for length in range(search_limit, min_bind - 1, -1):
                    if direction == "Fwd": cand = template[:length]
                    else: cand = template[-length:]
                    
                    tm_val = mt.Tm_NN(cand)
                    if 64.0 <= tm_val <= 68.5:
                        return cand, tm_val, tail_len+length, "Optimal"
                    candidates.append((cand, tm_val, tail_len+length))
                
                if candidates:
                    candidates.sort(key=lambda x: abs(x[1] - 66.25))
                    best = candidates[0]
                    return best[0], best[1], best[2], "Warning: Tm deviation"
                return str(template[:20]), 0, 0, "FAIL"
        
        # 3. Source Summary Lines
        for idx, frag in enumerate([f1, f2]):
            s_num = idx + 1
            info = frag["info"]
            
            if info['type'] == 'RE':
                bands_str = ", ".join(map(str, info['all_bands']))
                line = f"{s_num}. {frag['name']} cut with {info['enzymes']} --> Save {info['phy_size']} ({bands_str})"
            else:
                # PCR Mode for Source Fragment
                # Generate Primers
                f_id, r_id = get_next_pair_ids()
                
                # Design sequences (Simple amplification of the Physical Seq)
                fwd_seq, tm_f, l_f, n_f = optimize_bind_generic(frag['phy_seq'], "Fwd", gap_mode=False)
                # Rev Bind: Top strand 3' end. Primer is RC.
                rev_bind, tm_r, l_r, n_r = optimize_bind_generic(frag['phy_seq'], "Rev", gap_mode=False)
                final_rev = rev_bind.reverse_complement()
                
                # Log details
                detail_logs.append(f"\n🔸 Source #{s_num} PCR Primers ({frag['name']}):")
                detail_logs.append(f"     👉 {f_id}: 5'-{fwd_seq}-3' (Tm:{tm_f:.1f}, Len:{l_f})")
                detail_logs.append(f"     👉 {r_id}: 5'-{final_rev}-3' (Tm:{tm_r:.1f}, Len:{l_r})")

                # Summary Line (Updated format: No band list, just ID and size)
                line = f"{s_num}. {frag['name']} by PCR ({f_id} and {r_id}) --> {info['phy_size']} bp"
                
            summary_lines.append(line)

        # 4. Helper for Gap PCR Design (Logic v4.3)
        def design_pcr_primers(gap_seq_obj, end_frag, start_frag):
            # Calculate IDs
            fwd_id, rev_id = get_next_pair_ids()
            
            # Forward
            fwd_tail = end_frag['phy_seq'][-15:]
            b_fwd, tm_f, l_f, n_f = optimize_bind_generic(gap_seq_obj, "Fwd", gap_mode=True)
            final_fwd = fwd_tail + b_fwd
            
            # Reverse
            rev_tail = start_frag['phy_seq'][:15]
            b_rev_top, tm_r, l_r, n_r = optimize_bind_generic(gap_seq_obj, "Rev", gap_mode=True)
            full_top_rev = b_rev_top + rev_tail
            final_rev = full_top_rev.reverse_complement()
            
            # Log Details
            detail_logs.append(f"     👉 {fwd_id}: 5'-{final_fwd}-3' (Tm:{tm_f:.1f}, Len:{l_f}, {n_f})")
            detail_logs.append(f"     👉 {rev_id}: 5'-{final_rev}-3' (Tm:{tm_r:.1f}, Len:{l_r}, {n_r})")
            
            return fwd_id, rev_id

        # 5. Gap Analysis Loop
        gap_defs = [ (f1, f2, 1), (f2, f1, 2) ] # Junction 1, Junction 2
        
        for end_frag, start_frag, g_idx in gap_defs:
            # Calc Gap
            g_s = (end_frag['end'] % f_len) + 1
            g_e = (start_frag['start'] - 2) % f_len + 1
            
            is_adj = (((end_frag['end'] % f_len) + 1) == start_frag['start'])
            gap_seq_obj = Seq("")
            if not is_adj:
                gap_seq_obj = get_subseq(final_seq, g_s, g_e)
            
            gap_len = len(gap_seq_obj)
            line_idx = 2 + g_idx # Line 3 or 4
            
            detail_logs.append(f"\n🔸 Gap {g_idx} Analysis ({end_frag['name']} -> {start_frag['name']}):")
            
            if gap_len <= 60:
                # Oligo Strategy
                hom_l = end_frag['phy_seq'][-15:]
                hom_r = start_frag['phy_seq'][:15]
                full_oligo_top = hom_l + gap_seq_obj + hom_r
                full_oligo_btm = full_oligo_top.reverse_complement()
                
                summ = f"{line_idx}. Gap {g_idx} by oligo (5' {str(full_oligo_top)[:20]}..., 5' {str(full_oligo_btm)[:20]}...)"
                summary_lines.append(summ)
                
                detail_logs.append(f"   Strategy: Oligo Bridging (Total Len: {len(full_oligo_top)}bp)")
                detail_logs.append(f"   Top:    5'-{full_oligo_top}-3'")
                detail_logs.append(f"   Bottom: 5'-{full_oligo_btm}-3'")
                
            else:
                # PCR Strategy
                f_id, r_id = design_pcr_primers(gap_seq_obj, end_frag, start_frag)
                amplicon_size = gap_len + 30 # Gap + 2*Overhangs
                # UPDATED FORMAT: Removed "for Insert"
                summ = f"{line_idx}. Gap {g_idx} by PCR ({f_id} and {r_id}), {amplicon_size} bp"
                summary_lines.append(summ)

        # =========================================
        # Final Output Printing
        # =========================================
        self.log("================ 1. SUMMARY ================")
        for line in summary_lines:
            self.log(line)
            
        self.log("\n================ 2. DETAILED REPORT ================")
        # Print Fragment Info first
        self.log("\n[Fragment Details]")
        for idx, frag in enumerate([f1, f2]):
            info = frag["info"]
            self.log(f"Fragment #{idx+1} ({frag['name']}):")
            self.log(f"  - Range: {frag['start']} ~ {frag['end']} (Strand {frag['strand']})")
            if info['type'] == 'RE':
                self.log(f"  - Enzymes: {info['enzymes']}")
            self.log(f"  - Size: {info['phy_size']} bp")
            if info['phy_size'] <= 60:
                 self.log(f"  ⚠️ Warning: Insert is small (<=60bp). Consider synthetic order.")

        # Print Gap/Primer Details
        self.log("\n[Gap & Primer Details]")
        for l in detail_logs:
            self.log(l)

if __name__ == "__main__":
    root = tk.Tk()
    app = AutoGapApp(root)
    root.mainloop()