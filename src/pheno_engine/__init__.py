# -*- coding: utf-8 -*-
"""pheno_engine — motor de fenometria por-ciclo, rule-free, para series temporais de NDVI.

Uma definicao so' dos eixos, compartilhada pelo anotador (ts-annotator), pelo navegador
(cycle-navigator) e pelos experimentos do artigo. E' isso que faz "a leitura que o usuario move na
ferramenta e a leitura por tras das figuras publicadas sao o mesmo codigo" ser verdade por
construcao, e nao por promessa.

    from pheno_engine import derive_feat
    F = derive_feat(nd, floor=0.19, slope_min=0.10, leg_floor=0.48, leg_weight=1.0)

`nd` e' (H, W, T) de NDVI. `derive_feat` devolve um dict com todos os eixos: intensidade por ciclo
(a1/a2/a3), contagem fracionaria (ncyc), plantio e colheita (sos_k/eos_k), duracao e pousio
(wid_k/fal_k) e atividade na seca (dry/dry_act).
"""
from pheno_engine.pheno import derive_feat
from pheno_engine.leg_engine import decompose, valid_peaks

__all__ = ["derive_feat", "decompose", "valid_peaks"]
__version__ = "0.1.0"
