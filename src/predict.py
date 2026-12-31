"""Python prediction engine: the twin of ``predict()`` in app/heo_engine.js.

Until now the only complete predictor was the web page. The Python side could compute
descriptors (features.py) and read formulas (formula.py), but turning a formula into a
structural family, a lattice parameter and a powder pattern required opening the browser:
nothing could be scripted, and a list of two hundred formulas could not be scored.

This module does what the page does, with the standard library only and from the same
files (app/heo_model.json, data/reference/, data/thermo/):

    from predict import Predictor
    p = Predictor()
    r = p.predict("(FeCoNiCrMn)3O4")
    r["family"], r["probability"], r["lattice"]["a"], r["in_domain"]

``tools/heo_predict.py`` is the command-line front end (one formula, or a CSV file).
``tools/parity_check.py`` compares every number returned here with the JavaScript engine.
"""
import csv
import json
import math
import os

import features
import formula
import lattice
import radii
import radius_rule

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MIN_CATIONS = 4          # the page refuses to predict below four cations; so does this
TRAINED_MIN_CATIONS = 5  # every training composition has at least five
TWO_THETA_MAX = 80.0
# continuous profile of the simulated pattern (PROFILE in heo_engine.js)
PROFILE = {"fwhm": 0.15, "step": 0.02, "tt_min": 10.0, "tt_max": 80.0, "eta": 0.5}
# columns of the flat record of a prediction (ROW_COLUMNS in heo_engine.js)
ROW_COLUMNS = ["cations", "frac", "proto", "p", "proto_2", "p_2", "in_domain", "ad", "n_base",
               "a_predit", "a_tol_pct", "a_source", "rho_xray_g_cm3", "rho_tol_pct",
               "dH_ox_eV_per_O", "p_rocksalt_thermo", "flags", "warnings", "error"]
M_OXYGEN = 15.999
AVOGADRO_A3 = 0.602214076   # Avogadro constant x 1e-24: cm3 per cubic angstrom, per mole


class PredictionError(ValueError):
    """The input cannot be turned into a prediction (unreadable formula, cation without
    tabulated properties, fewer than four cations)."""


def _read_json(root, *parts):
    with open(os.path.join(root, *parts), encoding="utf-8") as fh:
        return json.load(fh)


def _read_csv(root, *parts):
    with open(os.path.join(root, *parts), encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def lattice_payload(root=ROOT):
    """Data of the lattice model in the form the page embeds (``LATTICE``): the Shannon
    table and the rules read by lattice() in app/heo_engine.js, the error per family
    found on the measured high-entropy oxides (tools/validate_lattice.py), shown as the
    uncertainty of a predicted lattice parameter, and the density error observed per
    lattice model (tools/validate_density.py)."""
    path = os.path.join(root, "data", "reference", "lattice_validation.json")
    val = _read_json(root, "data", "reference", "lattice_validation.json") \
        if os.path.exists(path) else None
    out = {"shannon": radii.load(root)["radii"],
           "rules": _read_json(root, "data", "reference", "lattice_rules.json"),
           "mae_pct": {f: (val["families"][f]["uncertainty_pct"] if val else None)
                       for f in lattice.rules()["families"]},
           "n_heo": {f: (val["families"][f]["heo"]["n"] if val else 0)
                     for f in lattice.rules()["families"]},
           "spinel_selection": ({"n": val["spinel_selection"]["n"],
                                 "chgnet": val["spinel_selection"]["chgnet"]["mae_pct"],
                                 "geometric": val["spinel_selection"]["geometric"]["mae_pct"]}
                                if val else None)}
    path = os.path.join(root, "data", "reference", "density_validation.json")
    if os.path.exists(path):
        out["rho"] = _read_json(root, "data", "reference", "density_validation.json")
    return out


# ------------------------------------------------------------- thermo payload ----
def thermo_payload(root=ROOT):
    """Step-1/2 results of thermo/ in the form the page embeds (``THERMO``): the
    per-cation surrogates and the values computed directly with CHGNet. None when
    thermo/ has not been run. tools/build_app.py inlines exactly this object."""
    d = os.path.join(root, "data", "thermo")
    if not os.path.exists(os.path.join(d, "oxidation_surrogate.json")):
        return None
    s = _read_json(root, "data", "thermo", "oxidation_surrogate.json")

    def covered(block):
        # a cation seen in a single calculated system has an undetermined weight; some
        # cations are outside the chemistry the descriptor describes (not_covered)
        n = block.get("n_systems_per_element") or [2] * len(block["elements"])
        out = block.get("not_covered") or {}
        return [e for e, k in zip(block["elements"], n) if k >= 2 and e not in out]
    out = {"ox": {"elements": s["elements"], "cov": covered(s), "h": s["h_eV_per_O"],
                  "mae": s["loo_mae"],
                  "b0": s["logistic"]["intercept"], "b1": s["logistic"]["slope"],
                  "switch": s["logistic"]["switch_eV_per_O"], "auc": s["auc_system"],
                  "n": s["n_systems"],
                  "lco_comp": s["leave_cation_out"]["composition"],
                  "lco_switch": s["leave_cation_out"]["aiguillage"]},
           "lat": None, "systems": {}}
    lat = s.get("spinel_lattice")
    if lat:
        out["lat"] = {"elements": lat["elements"], "cov": covered(lat), "a": lat["a_i_A"],
                      "k": lat["k"], "mae_pct": lat["measured_mae_pct"]}
    k = _read_json(root, "data", "thermo", "spinel_calibration.json")["k"]
    for r in _read_csv(root, "data", "thermo", "oxidation_descriptor.csv"):
        out["systems"][r["system"]] = {"dh": round(float(r["dH_ox_corr_eV_per_O"]), 3),
                                       "a": round(float(r["a_sp_A"]) * k, 3),
                                       "frac": json.loads(r["frac"])}
    bench = _read_csv(root, "data", "thermo", "rocksalt_benchmark.csv")
    if bench:
        agg = {}
        for r in bench:
            agg.setdefault(r["system"], []).append((float(r["dH_mix_meV_atom"]),
                                                    float(r["sigma_bonds_A"])))
        th = _read_json(root, "data", "thermo", "rocksalt_thresholds.json")
        th_h, th_s = th["dH_mix_meV_atom"], th["sigma_A"]
        out["rs_threshold"] = {"dh": th_h, "sigma": th_s}
        for sysk, v in agg.items():
            h_ = sum(x for x, _ in v) / len(v)
            s_ = sum(y for _, y in v) / len(v)
            e = out["systems"].setdefault(sysk, {})
            e["rs"] = {"dh": round(h_, 1), "sigma": round(s_, 3),
                       "single": bool(h_ <= th_h + 1e-9 and s_ <= th_s + 1e-9)}
    if os.path.exists(os.path.join(d, "vacancy_heo.csv")):
        for r in _read_csv(root, "data", "thermo", "vacancy_heo.csv"):
            e = out["systems"].setdefault(r["system"], {})
            e["ev"] = round(float(r["E_vac_mean_eV"]), 2)
            e["evmin"] = round(float(r["E_vac_min_eV"]), 2)
    return out


# ------------------------------------------------------------------- trees -------
def tree_value(nodes, x):
    """node = [feature_idx | -1 for leaf, threshold, left, right, value, missing_left]"""
    i = 0
    while True:
        n = nodes[i]
        if n[0] < 0:
            return n[4]
        v = x[n[0]]
        if v is None or (isinstance(v, float) and math.isnan(v)):
            i = n[2] if n[5] else n[3]
        else:
            i = n[2] if v <= n[1] else n[3]


def raw_predict(model, x):
    raw = list(model["baseline"])
    for it in model["trees"]:
        for k in range(len(model["classes"])):
            raw[k] += tree_value(it[k], x)
    return raw


def softmax(raw, temperature):
    """Deliberately the naive accumulation of heo_engine.js, not math.fsum."""
    z = [v / temperature for v in raw]
    mx = max(z)
    ex = [math.exp(v - mx) for v in z]
    s = 0.0
    for v in ex:
        s += v
    return [v / s for v in ex]


# ---------------------------------------------------------------- predictor ------
class Predictor:
    """Loads the published model once; ``predict`` is then a pure function of its input.

    ``context()`` returns the data the JavaScript engine reads as globals, so that the
    parity check feeds both engines the very same objects.
    """

    def __init__(self, root=ROOT):
        self.root = root
        bundle = _read_json(root, "app", "heo_model.json")
        self.bundle = bundle
        self.model = bundle["model"]
        self.featnames = bundle["featnames"]
        self.onehot = bundle["onehot"]
        self.ad = bundle["ad"]
        self.elements = _read_json(root, "data", "reference", "element_properties.json")
        self.lattice = lattice_payload(root)
        self.xrd = _read_json(root, "data", "reference", "xrd_prototypes.json")
        self.thermo = thermo_payload(root)
        self._known = None

    def context(self):
        self.known_entries([])
        return {"ELEM": self.elements, "PROPS": self.bundle["props"], "ONEHOT": self.onehot,
                "FEATNAMES": self.featnames, "MODEL": self.model, "AD": self.ad,
                "LATTICE": self.lattice, "XRD": self.xrd, "THERMO": self.thermo,
                "DBSET": self._known, "REPORT_FEATS": []}

    # -- database lookup -----------------------------------------------------------
    def known_entries(self, cations):
        """Number of database entries with exactly this set of cations."""
        if self._known is None:
            self._known = {}
            for r in _read_csv(self.root, "data", "heo_database.csv"):
                self._known[r["sysk"]] = self._known.get(r["sysk"], 0) + 1
        return self._known.get("-".join(sorted(cations)), 0)

    # -- applicability domain ------------------------------------------------------
    def ad_distance(self, x):
        ad = self.ad
        z = [(x[j] - ad["mean"][i]) / ad["scale"][i] for i, j in enumerate(ad["idx"])]
        ds = []
        for row in ad["rows"]:
            d = 0.0
            for zi, ri in zip(z, row):
                d += (zi - ri) ** 2
            ds.append(d)
        ds.sort()
        acc = 0.0
        for d in ds[:ad["k"]]:
            acc += math.sqrt(d)
        return acc / ad["k"]

    # -- lattice parameter ---------------------------------------------------------
    def lattice_detail(self, proto, frac):
        """Geometric lattice model of src/lattice.py: {'a', 'ions', 'notes', ...}, or
        None when the prototype has no model or an ion has no Shannon radius."""
        if proto not in lattice.rules()["families"]:
            return None
        try:
            return lattice.predict(proto, frac, self.elements)
        except lattice.LatticeError:
            return None

    def geometric_lattice(self, proto, frac):
        """Lattice parameter from Shannon radii and the published relation of the
        prototype (src/lattice.py), None when there is no model."""
        r = self.lattice_detail(proto, frac)
        return r["a"] if r else None

    def thermo_lattice(self, proto, frac):
        """CHGNet additive model for spinels made of covered cations, else None."""
        th = self.thermo
        if proto != "spinel" or not th or not th.get("lat"):
            return None
        L = th["lat"]
        cov = L.get("cov") or L["elements"]
        els = sorted(frac)
        if not all(e in cov for e in els):
            return None
        return L["k"] * features.wsum([L["a"][L["elements"].index(e)] for e in els],
                                      [frac[e] for e in els])

    # -- oxidation enthalpy --------------------------------------------------------
    def thermo_ox(self, frac):
        """Oxidation enthalpy rocksalt -> spinel and the tendency in air it implies."""
        th = self.thermo
        if not th:
            return None
        ox = th["ox"]
        cov = ox.get("cov") or ox["elements"]
        els = sorted(frac)
        missing = [e for e in els if e not in cov]
        if missing:
            return {"covered": False, "missing": missing}
        dh_add = features.wsum([ox["h"][ox["elements"].index(e)] for e in els],
                               [frac[e] for e in els])
        exact = th["systems"].get("-".join(els))
        direct = bool(exact and "dh" in exact and exact.get("frac")
                      and all(abs(exact["frac"].get(e, 0) - frac[e]) < 0.02 for e in els))
        dh = exact["dh"] if direct else dh_add
        p = 1 / (1 + math.exp(-(ox["b0"] + ox["b1"] * dh)))
        return {"covered": True, "missing": [], "dh_ox_eV_per_O": dh, "direct": direct,
                "uncertainty_eV_per_O": None if direct else ox["mae"],
                "p_rocksalt": p,
                "verdict": "rocksalt" if p > 0.7 else "spinel" if p < 0.3 else "boundary",
                "system": exact}

    # -- theoretical density -------------------------------------------------------
    def xray_density(self, proto, frac, a):
        """Theoretical (X-ray) density in g/cm3: mass of the prototype cell over its
        volume. Every cation site carries the composition (split between A and B for
        ordered prototypes) and every oxygen site is full. Exact once ``a`` is known —
        pass a measured lattice parameter to get the reference density of a sintered
        pellet; with a predicted ``a`` the relative error is three times that of ``a``.
        Oxygen vacancies are not modelled: a fluorite rich in trivalent cations is lighter
        than this value (QC/density_validation.txt)."""
        P = self.xrd["prototypes"].get(proto)
        if not P or not a:
            return None
        occ = self._site_occupancies(proto, frac)
        mass = 0.0
        for t in P["nsites"]:
            m = 0.0
            for el in occ[t]:
                m += occ[t][el] * (M_OXYGEN if el == "O" else self.elements[el]["mass"])
            mass += P["nsites"][t] * m
        return mass / (AVOGADRO_A3 * a * a * a)

    def density_uncertainty_pct(self, source, lattice_pct):
        """Relative uncertainty of a density computed from a predicted lattice parameter:
        three times that of the lattice parameter, or the mean error observed for this
        lattice model on measured high-entropy oxides when that is larger."""
        seen = (self.lattice.get("rho") or {}).get("geo" if source == "geometric" else source)
        return max(3 * lattice_pct, seen["mae_pct"] if seen else 0.0)

    # -- powder pattern ------------------------------------------------------------
    def _f_atom(self, el, s):
        s2 = s * s
        g = 0.0
        for a, b in self.xrd["scattering"][el]:
            g += a * math.exp(-b * s2)
        return self.xrd["Z"][el] - 41.78214 * s2 * g

    def _site_occupancies(self, proto, frac):
        P = self.xrd["prototypes"][proto]
        occ = {}
        if P["ordered"]:
            A, B = features.ab_split(frac, self.elements)
            for t in P["nsites"]:
                occ[t] = A if t == "A" else B if t == "B" else {"O": 1}
        else:
            for t in P["nsites"]:
                occ[t] = {"O": 1} if t[0] == "O" else frac
        return occ

    def simulate_pattern(self, proto, frac, a, tt_max=TWO_THETA_MAX, lam=None):
        """Kinematic powder pattern of the cubic prototype: positions from ``a``,
        intensities from the site occupancies; ``lam`` defaults to Cu K-alpha1. Each
        reflection carries q2 = h2 + k2 + l2. Mirrors simulatePattern() term for term."""
        P = self.xrd["prototypes"].get(proto)
        if not P:
            return []
        occ = self._site_occupancies(proto, frac)
        lam = lam or self.xrd["wavelength"]
        s_max = math.sin((tt_max / 2) * math.pi / 180)
        acc, hkl, q2 = {}, {}, {}
        for e in P["refl"]:
            st = lam * math.sqrt(e["q2"]) / (2 * a)
            if st > s_max or st >= 1:
                continue
            s = st / lam
            fr = fi = 0.0
            for t in e["G"]:
                f = 0.0
                for el in occ[t]:
                    f += occ[t][el] * self._f_atom(el, s)
                fr += f * e["G"][t][0]
                fi += f * e["G"][t][1]
            th = math.asin(st)
            lp = (1 + math.cos(2 * th) ** 2) / (math.sin(th) ** 2 * math.cos(th))
            inten = (fr * fr + fi * fi) * lp * e["n"]
            tt = f"{2 * th * 180 / math.pi:.3f}"
            acc[tt] = acc.get(tt, 0) + inten
            if tt not in hkl:
                hkl[tt], q2[tt] = "".join(str(h) for h in e["hkl"]), e["q2"]
        peaks = [{"two_theta": float(k), "intensity": v, "hkl": hkl[k], "q2": q2[k]}
                 for k, v in acc.items()]
        mx = max([p["intensity"] for p in peaks] + [1e-30])
        for p in peaks:
            p["intensity"] = 100 * p["intensity"] / mx
        return sorted((p for p in peaks if p["intensity"] > 0.4), key=lambda p: p["two_theta"])

    def profile(self, pattern, fwhm=None, step=None, tt_min=None, tt_max=None, eta=None):
        """Continuous profile of a stick pattern: pseudo-Voigt peaks of constant width on
        a regular 2-theta grid, scaled to 100. Returns the list of (2-theta, intensity).
        The width is instrumental, not predicted. Mirrors patternProfile()."""
        o = dict(PROFILE)
        for k, v in (("fwhm", fwhm), ("step", step), ("tt_min", tt_min), ("tt_max", tt_max),
                     ("eta", eta)):
            if v is not None:
                o[k] = v
        n = int(math.floor((o["tt_max"] - o["tt_min"]) / o["step"] + 0.5))   # Math.round
        xs, ys = [], []
        for i in range(n + 1):
            x = o["tt_min"] + i * o["step"]
            y = 0.0
            for p in pattern:
                u = (x - p["two_theta"]) / o["fwhm"]
                u2 = u * u
                y += p["intensity"] * (o["eta"] / (1 + 4 * u2)
                                       + (1 - o["eta"]) * math.exp(-4 * math.log(2) * u2))
            xs.append(x)
            ys.append(y)
        mx = max(ys) if ys else 0.0
        return [(x, 100 * y / mx if mx > 0 else 0.0) for x, y in zip(xs, ys)]

    # -- input -----------------------------------------------------------------------
    def read(self, composition):
        """Formula string or {element: amount} -> (fractions, flags, formula text)."""
        if isinstance(composition, dict):
            raw = {e: float(v) for e, v in composition.items() if float(v) > 0}
            text, flags = None, []
        else:
            text = str(composition).strip()
            raw = formula.cation_fractions(text, self.elements)
            parsed = formula.parse(text, self.elements)
            flags = sorted(parsed.flags)
            if raw and parsed.non_oxide:
                raise PredictionError("pas un oxyde : " + ", ".join(parsed.non_oxide)
                                      + " sans oxygène dans la formule ; le modèle ne connaît "
                                      "que des oxydes")
        unknown = sorted(e for e in raw if e not in self.elements)
        if unknown:
            raise PredictionError("cation sans propriétés tabulées : " + ", ".join(unknown))
        if len(raw) < 2:
            raise PredictionError("formule non lue : écrivez-la comme dans un article, "
                                  "par exemple La(CrMnFeCoNi)O3")
        if len(raw) < MIN_CATIONS:
            raise PredictionError(f"{len(raw)} cations lus ({', '.join(sorted(raw))}) : "
                                  f"il en faut au moins {MIN_CATIONS}")
        tot = features.nsum(raw[e] for e in sorted(raw))
        return {e: raw[e] / tot for e in sorted(raw)}, flags, text

    # -- flat record -----------------------------------------------------------------
    def record(self, composition):
        """One line of a table of predictions: every value as text, in ROW_COLUMNS order.
        An input that cannot be predicted gives an empty line with its reason in ``error``
        instead of an exception. Mirrors predictRow() of heo_engine.js character for
        character (tools/parity_check.py), so the page and the command line export the
        same file."""
        row = {k: "" for k in ROW_COLUMNS}
        try:
            r = self.predict(composition, pattern=False)
        except PredictionError as exc:
            row["error"] = str(exc)
            return row
        order = list(r["probabilities"].items())
        lat, th = r["lattice"], r["thermo"]
        row.update({
            "cations": "-".join(r["fractions"]),
            "frac": json.dumps({e: round(x, 6) for e, x in r["fractions"].items()}),
            "proto": r["family"], "p": f"{r['probability']:.4f}",
            "proto_2": order[1][0], "p_2": f"{order[1][1]:.4f}",
            "in_domain": str(int(r["in_domain"])), "ad": f"{r['ad_distance']:.3f}",
            "n_base": str(r["known_entries"]),
            "flags": ";".join(r["flags"]), "warnings": " ; ".join(r["warnings"]),
        })
        if lat:
            row.update({"a_predit": f"{lat['a']:.4f}", "a_tol_pct": f"{lat['uncertainty_pct']:.2f}",
                        "a_source": lat["source"],
                        "rho_xray_g_cm3": f"{lat['density_g_cm3']:.3f}",
                        "rho_tol_pct": f"{lat['density_uncertainty_pct']:.1f}"})
        if th and th["covered"]:
            row.update({"dH_ox_eV_per_O": f"{th['dh_ox_eV_per_O']:.3f}",
                        "p_rocksalt_thermo": f"{th['p_rocksalt']:.3f}"})
        return row

    # -- prediction ------------------------------------------------------------------
    def predict(self, composition, pattern=True):
        """Full prediction for a formula written as in a paper, or for a dictionary of
        cation amounts. Raises PredictionError when no prediction is possible."""
        frac, flags, text = self.read(composition)
        names, x = features.featurize(frac, self.elements, self.onehot)
        assert names == self.featnames, "descriptor order differs from the model export"
        probs = softmax(raw_predict(self.model, x), self.model["temperature"])
        classes = self.model["classes"]
        order = sorted(range(len(classes)), key=lambda i: -probs[i])
        top = classes[order[0]]
        d = self.ad_distance(x)
        in_domain = d <= self.ad["threshold"]

        geo = self.lattice_detail(top, frac)
        a, pct, src, notes = None, None, None, []
        if geo is not None:
            a, pct, src, notes = geo["a"], self.lattice["mae_pct"][top], "geometric", geo["notes"]
        a_th = self.thermo_lattice(top, frac)
        if a_th is not None:
            a, pct, src, notes = a_th, self.thermo["lat"]["mae_pct"], "chgnet", []
        cell = None
        if a is not None:
            rho = self.xray_density(top, frac, a)
            rho_pct = self.density_uncertainty_pct(src, pct)
            cell = {"a": a, "uncertainty_pct": pct, "uncertainty_A": a * pct / 100,
                    "source": src, "space_group": self.xrd["prototypes"][top]["sg"],
                    "density_g_cm3": rho, "density_uncertainty_pct": rho_pct,
                    "density_uncertainty_g_cm3": rho * rho_pct / 100, "notes": notes}

        warnings = [n for n in notes if n.startswith("cation volumineux")]
        if not in_domain:
            warnings.append("hors du domaine d'applicabilité : le modèle extrapole, "
                            "la probabilité n'a pas de valeur")
        if len(frac) < TRAINED_MIN_CATIONS:
            warnings.append(f"{len(frac)} cations : le modèle est entraîné sur "
                            f"{TRAINED_MIN_CATIONS} cations ou plus")
        if probs[order[0]] - probs[order[1]] < 0.25:
            warnings.append(f"prédiction peu tranchée entre {top} et {classes[order[1]]}")
        # second opinion, shown beside the prediction and never in its place: protocol 12
        advised, ratio = radius_rule.arbitrate(top, frac, self.elements)
        if advised != top:
            warnings.append(f"règle des rayons : plutôt {advised} (rA/rB = {ratio:.3f}) ; entre ces "
                            "deux familles, elle est plus fiable que le modèle")

        return {
            "formula": text, "fractions": frac, "flags": flags,
            "family": top, "probability": probs[order[0]],
            "probabilities": {classes[i]: probs[i] for i in order},
            "margin": probs[order[0]] - probs[order[1]],
            "radius_rule": {"family": advised, "ratio": ratio} if ratio is not None else None,
            "ad_distance": d, "ad_threshold": self.ad["threshold"], "in_domain": in_domain,
            "known_entries": self.known_entries(frac),
            "lattice": cell,
            "thermo": self.thermo_ox(frac),
            "pattern": (self.simulate_pattern(top, frac, a) if (pattern and a) else []),
            "descriptors": dict(zip(names, x)),
            "warnings": warnings,
        }


if __name__ == "__main__":
    r = Predictor().predict("(FeCoNiCrMn)3O4")
    print(f"{r['formula']} — {r['family']} ({100 * r['probability']:.0f} %), "
          f"a = {r['lattice']['a']:.3f} Å, {len(r['pattern'])} réflexions")
