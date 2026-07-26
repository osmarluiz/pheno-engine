"""Motor SUBIDA/DESCIDA (rule-free) — protótipo do modelo de intensificação fracionário.

Em vez de detectar "picos" e aplicar regras (proeminência/ombro/borda/janela), decompõe a
curva NDVI em pernas monótonas e deixa o usuário definir o que é "ciclo real" via UM limiar
de amplitude (+ slope opcional). O nº de ciclos vira fracionário e contínuo:

    nº de ciclos = (subidas + descidas válidas) / 2

onde uma subida/descida é "válida" se sua PROEMINÊNCIA (altura acima do vale adjacente,
limitado por terreno mais alto) >= amplitude mínima. A proeminência já FUNDE picos separados
por vãozinho raso (o pico menor é filtrado sozinho) — sem regra de merge explícita.

Meios-passos (0.5) saem das bordas: começou caindo (cauda do ano anterior) / terminou subindo
(safra nova pela metade). São contados pelo termo "+1" da fórmula (a perna borda→1º extremo).
"""
import numpy as np

MONTHS = ["Oct", "Nov", "Dec", "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep"]


def _prominence(nd):
    """Proeminência local de cada mês (estilo scipy.peak_prominences), vetorizada em T.
    DIFERENÇA: quando um lado do pico chega na BORDA sem achar terreno mais alto, esse lado é
    ABERTO (o cultivo pode se estender antes do Out / depois do Set) -> não penaliza. Assim um
    pico início-alto (subida pequena, queda grande) tem proeminência = a queda = vira ciclo."""
    H, W, T = nd.shape
    prom = np.zeros((H, W, T), np.float32)
    for j in range(T):
        pk = nd[..., j]
        lb = np.full((H, W), np.inf, np.float32); hit = np.zeros((H, W), bool)
        for k in range(j - 1, -1, -1):
            hk = nd[..., k]; lb = np.where(hit, lb, np.minimum(lb, hk)); hit = hit | (hk > pk)
        rb = np.full((H, W), np.inf, np.float32); hitr = np.zeros((H, W), bool)
        for k in range(j + 1, T):
            hk = nd[..., k]; rb = np.where(hitr, rb, np.minimum(rb, hk)); hitr = hitr | (hk > pk)
        # ESQUERDA aberta se sem terreno mais alto (o cultivo pode vir de antes do Out) -> a
        # proeminência do 1º pico = a QUEDA (colheita) à direita. DIREITA sempre limitada (pico
        # no fim sem colheita cai p/ prom 0 = vira ½fim, não ciclo cheio).
        left_base = np.where(hit, lb, -np.inf)
        right_base = np.where(np.isinf(rb), pk, rb)     # borda direita vazia (último mês) -> prom 0
        prom[..., j] = pk - np.maximum(left_base, right_base)
    return prom


def decompose(nd):
    """Pré-computa o que NÃO depende dos limiares (feito 1x por viewport). Retorna dict com
    proeminência de picos e vales, máscaras de extremo interior, passo máximo adjacente e o
    span total — tudo (H,W,T) ou (H,W). O limiar do usuário é aplicado depois em `count`."""
    H, W, T = nd.shape
    span = nd.max(2) - nd.min(2)
    prom_pk = _prominence(nd)                # só picos (a proeminência de vales não é usada)
    is_max = np.zeros((H, W, T), bool)
    is_min = np.zeros((H, W, T), bool)
    step = np.zeros((H, W, T), np.float32)
    for j in range(1, T - 1):          # extremos INTERIORES (bordas são endpoint, não pico)
        is_max[..., j] = (nd[..., j] > nd[..., j - 1]) & (nd[..., j] >= nd[..., j + 1])
        is_min[..., j] = (nd[..., j] < nd[..., j - 1]) & (nd[..., j] <= nd[..., j + 1])
        step[..., j] = np.maximum(np.abs(nd[..., j] - nd[..., j - 1]),
                                  np.abs(nd[..., j] - nd[..., j + 1]))
    # bordas: começou caindo? (desce do 1º p/ 2º mês) · terminou subindo? (sobe do penúlt. p/ últ.)
    starts_falling = nd[..., 0] - nd[..., 1]      # >0 = já começa caindo (magnitude da descida)
    ends_rising = nd[..., T - 1] - nd[..., T - 2]  # >0 = termina subindo (magnitude da subida)
    return dict(span=span, prom_pk=prom_pk, is_max=is_max, is_min=is_min,
                step=step, starts_falling=starts_falling, ends_rising=ends_rising, nd=nd)


def valid_peaks(dc, amp_min, slope_min=0.0):
    """Máscara (H,W,T) dos picos válidos (proeminência >= amp_min)."""
    pk = dc["is_max"] & (dc["prom_pk"] >= amp_min) & (dc["step"] >= slope_min)
    return pk, None
