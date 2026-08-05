# -*- coding: utf-8 -*-
"""O que este pacote promete, cobrado.

Os testes sao sobre INVARIANTES do motor, e nao sobre valores numericos de um dado especifico: um
teste que fixa "a1 == 0.42" quebra a cada mudanca de curva sem dizer nada sobre correcao. Os quatro
abaixo pegam as maneiras reais de o motor estar errado.
"""
import numpy as np
import pytest

from pheno_engine import derive_feat, decompose


def curva(picos, base=0.15, alt=0.5, T=12):
    """Curva sintetica com um pico por mes listado em `picos`."""
    t = np.arange(T, dtype=np.float32)
    y = np.full(T, base, np.float32)
    for m in picos:
        y = np.maximum(y, base + alt * np.exp(-0.5 * ((t - m) / 0.9) ** 2))
    return y.astype(np.float32)


def campo(*curvas):
    return np.stack(curvas)[None, :, :].astype(np.float32)   # (1, N, T)


def test_conta_os_ciclos_que_existem():
    nd = campo(curva([5]), curva([2, 8]), curva([1, 5, 9]))
    F = derive_feat(nd, floor=0.12, slope_min=0.0)
    assert list(F["npk"].ravel()) == [1, 2, 3]


def test_a_colheita_e_o_plantio_mais_a_duracao():
    """eos = sos + wid e' identidade, nao aproximacao. Se isso quebrar, os eixos de tempo se
    contradizem entre si e o artigo que os usa passa a somar coisas incompativeis."""
    rng = np.random.default_rng(0)
    nd = campo(*[curva(sorted(rng.choice(range(1, 11), size=k, replace=False)))
                 for k in (1, 2, 2, 3)])
    F = derive_feat(nd, floor=0.12, slope_min=0.0)
    ok = np.isfinite(F["sos1"]) & np.isfinite(F["wid1"]) & np.isfinite(F["eos1"])
    assert ok.any()
    assert np.allclose(F["eos1"][ok], (F["sos1"] + F["wid1"])[ok], atol=1e-6)


def test_o_piso_so_pode_tirar_ciclo_nunca_por():
    """Subir o piso e' apertar o criterio. Se um piso mais alto ACHAR mais ciclo, a monotonicidade
    que sustenta a varredura de ponto de operacao esta' quebrada."""
    rng = np.random.default_rng(1)
    nd = rng.uniform(0.1, 0.7, size=(4, 25, 12)).astype(np.float32)
    contagens = [derive_feat(nd, floor=f, slope_min=0.0)["npk"] for f in (0.05, 0.15, 0.30, 0.50)]
    for antes, depois in zip(contagens, contagens[1:]):
        assert (depois <= antes).all()


def test_leg_floor_e_leg_weight_nao_mudam_nada_por_omissao():
    """A promessa do commit que criou os dois parametros: por omissao o comportamento antigo e'
    reproduzido EXATAMENTE, senao todo chamador existente muda de resultado em silencio."""
    rng = np.random.default_rng(2)
    nd = rng.uniform(0.1, 0.7, size=(3, 20, 12)).astype(np.float32)
    antigo = derive_feat(nd, floor=0.19, slope_min=0.10)
    explicito = derive_feat(nd, floor=0.19, slope_min=0.10, leg_floor=0.19, leg_weight=0.5)
    for k in ("ncyc", "npk", "a1", "dry"):
        assert np.allclose(antigo[k], explicito[k], equal_nan=True), k


def test_decompose_nao_depende_dos_limiares():
    """decompose() e' a parte cara e cacheavel: ela nao pode ver floor nem slope_min, senao o
    navegador teria que recomputa-la a cada arrasto de slider."""
    rng = np.random.default_rng(3)
    nd = rng.uniform(0.1, 0.7, size=(2, 15, 12)).astype(np.float32)
    dc = decompose(nd)
    a = derive_feat(nd, dc=dc, floor=0.10, slope_min=0.0)["npk"]
    b = derive_feat(nd, dc=dc, floor=0.40, slope_min=0.0)["npk"]
    assert (b <= a).all() and (b != a).any()
