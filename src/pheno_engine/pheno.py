# -*- coding: utf-8 -*-
"""pheno.py — motor de fenometria POR-CICLO (rule-free). FONTE CANÔNICA dos eixos.

Extraído de CycleInspectWindow._derive_feat para ser compartilhado pela ferramenta (UI)
e pelos experimentos do paper — UMA definição só dos eixos: intensidade (amp / a_k),
nº de ciclos (ncyc fracionário), plantio/colheita (sos_k/eos_k), duração/pousio
(wid_k / fal_k), atividade-na-seca (dry / dry_act).

`derive_feat(nd, dc=None, floor, slope_min, leg_floor, leg_weight)` opera em nd (H,W,T) NDVI.
As pernas de borda têm limiar e peso próprios: `leg_floor` (None = usa `floor`) e `leg_weight`
(0.5 = meio ciclo, o padrão histórico; 1.0 = conta como ciclo inteiro). Se dc é None,
computa dc = leg_engine.decompose(nd). Retorna dict com todos os campos.
"""
import numpy as np
from ts_annotator.core import leg_engine as LE

_FLOOR = 0.08


def derive_feat(nd, dc=None, floor=_FLOOR, slope_min=0.0, leg_floor=None, leg_weight=0.5):
    """Modelo POR-CORCOVA rule-free. Corcovas = picos com proeminência >= piso de ruído
    (funde platôs). Além das 3 corcovas interiores (amp/pico/início/fim), extrai os MEIOS de
    borda — ½início (começou caindo) e ½fim (terminou subindo) — com amplitude, os SLOPES da
    subida, e as DISTÂNCIAS entre slots consecutivos. nº de ciclos = inteiras + 0.5·meios."""
    if dc is None:
        dc = LE.decompose(nd)
    H, W, T = nd.shape
    base = nd.min(2); mx = nd.max(2); amp = mx - base
    dry = nd[..., 8:12].mean(2)                     # verde na SECA (Jun-Set) = sinal de irrigação
    wet = nd[..., 2:6].mean(2)                      # verde na CHUVA (Dez-Mar)
    dry_wet = dry - wet                             # >0 = curva INVERTIDA = pivô de seca
    d = nd[..., 1:] - nd[..., :-1]                  # derivada (slope entre meses)
    idxa = np.arange(T)[None, None, :]
    prev_tr = np.clip(np.maximum.accumulate(np.where(dc["is_min"], idxa, -1), axis=2), 0, None)
    next_tr = np.minimum.accumulate(np.where(dc["is_min"], idxa, T - 1)[:, :, ::-1], axis=2)[:, :, ::-1]
    is_pk, _tr = LE.valid_peaks(dc, floor, 0.0)
    if slope_min > 0:                               # ciclo exige GREEN-UP ÍNGREME entre o VALE anterior e o pico
        steep = (d >= slope_min).astype(np.int16)
        cs0 = np.zeros((H, W, T), np.int16)
        cs0[..., 1:] = np.cumsum(steep, axis=2)
        steep_up = (cs0 - np.take_along_axis(cs0, prev_tr, 2)) > 0
        is_pk = is_pk & steep_up
    npk = is_pk.sum(2).astype(np.float32)
    order = np.cumsum(is_pk, axis=2)
    hgt = nd - base[..., None]

    def kth(k):
        sel = is_pk & (order == k)
        has = sel.any(2)
        m = np.where(has, sel.argmax(2).astype(np.float32), np.nan)
        h = np.where(has, np.clip(np.where(sel, hgt, -1.0).max(2), 0, None), 0.0)
        return m, h

    m1, a1 = kth(1); m2, a2 = kth(2); m3, a3 = kth(3)
    dry_act = np.zeros((H, W), np.float32)          # cultivo na SECA: maior vigor c/ pico em Jun-Set (>=idx8)
    for mk, ak in ((m1, a1), (m2, a2), (m3, a3)):
        dry_act = np.maximum(dry_act, np.where(np.isfinite(mk) & (mk >= 8), ak, 0.0))
    stp = np.arange(T - 1)[None, None, :]
    su_idx = np.where(d >= slope_min, stp, T)
    next_su = np.minimum.accumulate(su_idx[:, :, ::-1], 2)[:, :, ::-1]
    sd_idx = np.where(-d >= slope_min, stp, -1)
    prev_sd = np.maximum.accumulate(sd_idx, 2)

    def _at(arr, m):
        mi = np.clip(np.nan_to_num(m, nan=0), 0, arr.shape[2] - 1).astype(int)
        return np.take_along_axis(arr, mi[..., None], 2)[..., 0]

    def rsos(m):                                    # início = 1º passo íngreme do VALE ao pico (senão o vale)
        lo = _at(prev_tr, m); mi = np.nan_to_num(m, nan=0)
        ns = _at(next_su, np.clip(lo, 0, T - 2))
        sos = np.where(ns < mi, ns.astype(np.float32), lo.astype(np.float32))
        return np.where(np.isfinite(m), sos, np.nan)

    def reos(m):                                    # fim = fim do ÚLTIMO passo íngreme do pico ao VALE (senão o vale)
        hi = _at(next_tr, m); mi = np.nan_to_num(m, nan=0)
        pj = _at(prev_sd, np.clip(hi - 1, 0, T - 2))
        eos = np.where(pj >= mi, (pj + 1).astype(np.float32), hi.astype(np.float32))
        return np.where(np.isfinite(m), eos, np.nan)

    sos1, eos1 = rsos(m1), reos(m1)
    sos2, eos2 = rsos(m2), reos(m2)
    sos3, eos3 = rsos(m3), reos(m3)
    wid1 = eos1 - sos1; wid2 = eos2 - sos2; wid3 = eos3 - sos3

    def slope(a, m, s):
        return np.where(np.isfinite(m), a / np.maximum(m - s, 1.0), np.nan).astype(np.float32)
    slp1 = slope(a1, m1, sos1); slp2 = slope(a2, m2, sos2); slp3 = slope(a3, m3, sos3)

    ii = np.arange(T)[None, None, :]
    has1 = np.isfinite(m1)
    m1i = np.clip(np.nan_to_num(m1, nan=0).astype(int), 0, T - 1)
    pre_min = np.where(ii < np.maximum(m1i, 1)[..., None], nd, np.inf).min(2)
    hs_amp = np.where(has1 & (nd[..., 0] > pre_min + 1e-6), nd[..., 0] - pre_min, 0.0).astype(np.float32)
    eos_last = np.where(np.isfinite(m3), eos3, np.where(np.isfinite(m2), eos2, eos1))
    el = np.clip(np.nan_to_num(eos_last, nan=T - 1).astype(int), 0, T - 1)
    post = np.where(ii >= el[..., None], nd, -np.inf)
    post_max = post.max(2)
    nd_el = np.take_along_axis(nd, el[..., None], 2)[..., 0]
    he_amp = np.where(np.isfinite(eos_last), np.clip(post_max - nd_el, 0, None), 0.0).astype(np.float32)
    jjd = np.arange(T - 1)[None, None, :]
    if slope_min > 0:
        hs_amp = np.where(((-d >= slope_min) & (jjd < m1i[..., None])).any(2), hs_amp, 0.0)
        he_amp = np.where(((d >= slope_min) & (jjd >= el[..., None])).any(2), he_amp, 0.0)
    hs_m = np.where(hs_amp > 1e-6,
                    (np.where(jjd < m1i[..., None], -d, -np.inf).argmax(2) + 1).astype(np.float32), np.nan)
    he_m = np.where(he_amp > 1e-6,
                    np.where(jjd >= el[..., None], d, -np.inf).argmax(2).astype(np.float32), np.nan)

    tp_s = np.where(ii <= m1i[..., None], nd, np.inf).argmin(2).astype(np.float32)   # vale do ½início
    fal_s1 = np.where(has1, np.clip(sos1 - tp_s, 0, None), np.nan)                   # ½início → 1ª
    fal12 = sos2 - eos1                                                              # 1ª → 2ª
    fal23 = sos3 - eos2                                                              # 2ª → 3ª
    ts_e = (np.where(ii >= el[..., None], nd, np.inf).argmin(2)).astype(np.float32)  # vale do ½fim
    fal_e = np.where(np.isfinite(eos_last) & (he_amp > 1e-6), np.clip(ts_e - el, 0, None), np.nan)

    # Pernas de borda tem regra PROPRIA. Calibrado contra anotacao especializada
    # (experiments/fig04_anchor/edge_legs_rule.py, repo crop-continuum-paper): as populacoes sao
    # opostas -- pico interior candidato e' majoritariamente sinal (proeminencia mediana 0,53),
    # perna candidata e' ~94% ruido (amplitude mediana 0,06) -- entao a barra de evidencia difere.
    # E o que passa numa barra alta nao e' fragmento: conta como ciclo INTEIRO.
    # Defaults reproduzem o comportamento antigo (leg_floor=floor, leg_weight=0.5).
    lf = floor if leg_floor is None else leg_floor
    ncyc = npk + leg_weight * (hs_amp >= lf) + leg_weight * (he_amp >= lf)
    return dict(base=base, mx=mx, amp=amp, dry=dry, wet=wet, dry_wet=dry_wet, dry_act=dry_act,
                npk=npk, ncyc=ncyc,
                a1=a1, m1=m1, sos1=sos1, eos1=eos1, wid1=wid1, slp1=slp1,
                a2=a2, m2=m2, sos2=sos2, eos2=eos2, wid2=wid2, slp2=slp2,
                a3=a3, m3=m3, sos3=sos3, eos3=eos3, wid3=wid3, slp3=slp3,
                hs_amp=hs_amp, he_amp=he_amp, hs_m=hs_m, he_m=he_m,
                fal_s1=fal_s1, fal12=fal12, fal23=fal23, fal_e=fal_e)
