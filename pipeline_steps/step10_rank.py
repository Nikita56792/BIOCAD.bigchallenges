"""ШАГ 10 — Ранжирование мутаций (композитный скор).

АЛГОРИТМ:
  одинаковые мутации (одна позиция+замена) на разных ветках объединяем в кандидата,
  считаем 5 признаков (каждый 0..1) и складываем с весами:

    скор = 2.0·recurrence + 1.5·region + 1.0·replacement + 1.0·support + 1.0·persistence

    recurrence  = min(число_веток, 5) / 5     (повтор независимо → сильный сигнал отбора)
    region      = CDR3→1.0, CDR1/CDR2→0.7, FR→0.2
    replacement = 1 если меняет аминокислоту, иначе 0
    support     = max_support / 100           (надёжность ветки, UFBoot)
    persistence = 1 если хоть раз на внутренней ветке (унаследована кладой), иначе 0

  Сортируем по убыванию. Наверху — значимые замены в CDR на надёжных ветках:
  кандидаты в «полезные» мутации.

В реальном пайплайне это `biocode.ranking` (веса recurrence 2.0 / region 1.5 /
replacement 1.0 / support 1.0 / persistence 1.0).
"""
from __future__ import annotations

from common import CDR_REGIONS

WEIGHTS = {"recurrence": 2.0, "region": 1.5, "replacement": 1.0,
           "support": 1.0, "persistence": 1.0}


def _region_weight(region: str) -> float:
    if region == "CDR3":
        return 1.0
    if region in CDR_REGIONS:
        return 0.7
    return 0.2


def rank(mutations: list[dict]) -> list[dict]:
    # объединяем по (позиция, замена)
    agg: dict[tuple, dict] = {}
    for m in mutations:
        key = (m["position"], m["ref"], m["alt"])
        a = agg.setdefault(key, {"position": m["position"], "ref": m["ref"],
                                 "alt": m["alt"], "region": m["region"],
                                 "n_branches": 0, "replacement": False,
                                 "max_support": 0, "internal": False})
        a["n_branches"] += 1
        a["replacement"] |= (m["kind"] == "replacement")
        a["max_support"] = max(a["max_support"], m["support"])
        a["internal"] |= m["internal"]

    candidates = []
    for a in agg.values():
        feats = {
            "recurrence": min(a["n_branches"], 5) / 5,
            "region": _region_weight(a["region"]),
            "replacement": 1.0 if a["replacement"] else 0.0,
            "support": a["max_support"] / 100,
            "persistence": 1.0 if a["internal"] else 0.0,
        }
        score = sum(WEIGHTS[k] * feats[k] for k in WEIGHTS)
        candidates.append({**a, "features": feats, "score": round(score, 3)})
    candidates.sort(key=lambda c: c["score"], reverse=True)
    return candidates


def demo(mutations=None):
    from common import banner
    if mutations is None:
        import step07_build_tree
        import step08_ancestral
        import step09_mutations
        mutations = step09_mutations.extract_mutations(
            step07_build_tree.build_tree(*step08_ancestral._default()))
    banner("ШАГ 10 — Ранжирование мутаций (композитный скор)")
    cands = rank(mutations)
    print(f"{'ранг':<5}{'мут':<10}{'регион':<7}{'тип':<12}"
          f"{'recur':<7}{'reg':<5}{'rep':<5}{'sup':<6}{'per':<5}{'СКОР':>6}")
    for i, c in enumerate(cands, 1):
        f = c["features"]
        kind = "replace" if c["replacement"] else "synon"
        mut = f"поз{c['position']} {c['ref']}→{c['alt']}"
        print(f"{i:<5}{mut:<10}{c['region']:<7}{kind:<12}"
              f"{f['recurrence']:<7.2f}{f['region']:<5.1f}{f['replacement']:<5.0f}"
              f"{f['support']:<6.2f}{f['persistence']:<5.0f}{c['score']:>6.2f}")
    top = cands[0]
    print(f"\n→ ТОП: поз{top['position']} {top['ref']}→{top['alt']} "
          f"(значимая замена в {top['region']} на надёжной ветке) = {top['score']}")
    return cands


if __name__ == "__main__":
    demo()
