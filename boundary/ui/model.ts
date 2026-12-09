/** Finite relational scheme of the ToV boundary chain.
 *
 * Composition follows the standard order (S ∘ R)(x,z) = ∃y (x,y)∈R ∧ (y,z)∈S,
 * so the typed chain is R_SI ∘ R_MS ∘ R_VM ∘ R_IV ⊆ X_I × X_I.
 * The existential definition of Ω is the source of truth; ∘ must match it.
 */

export type LevelId = "I" | "V" | "M" | "S";
export type RelId = "IV" | "VM" | "MS" | "SI";

export type Atom = {
  id: string;
  name: string;
  /** Structural mark J. Only X_I uses it; other levels keep "". */
  mark: string;
};

export type Scheme = {
  spaces: Record<LevelId, Atom[]>;
  /** Keys `${fromId}|${toId}`. Ids never contain "|". */
  rels: Record<RelId, string[]>;
  /**
   * Fifth object: a law on one space, Λ ⊆ X_Я × X_Я.
   * Not a fifth transition. Realization is R_chain ∩ Λ.
   * Missing law means the total relation (the law cuts nothing).
   */
  law?: string[];
};

export const LEVEL_ORDER: LevelId[] = ["I", "V", "M", "S"];

export const REL_ORDER: RelId[] = ["IV", "VM", "MS", "SI"];

export const LEVEL_META: Record<
  LevelId,
  { title: string; space: string; given: string; bound: string }
> = {
  I: {
    title: "Я",
    space: "X_Я",
    given: "задающий канал",
    bound: "ограничиваемая реализация",
  },
  V: {
    title: "Вакуум",
    space: "X_V",
    given: "задаёт границу материи",
    bound: "ограничен границей Я",
  },
  M: {
    title: "Материя",
    space: "X_M",
    given: "задаёт границу вещества",
    bound: "ограничена границей вакуума",
  },
  S: {
    title: "Вещество",
    space: "X_S",
    given: "задаёт границу Я",
    bound: "ограничено границей материи",
  },
};

export const REL_META: Record<
  RelId,
  { from: LevelId; to: LevelId; sub: string; name: string }
> = {
  IV: { from: "I", to: "V", sub: "IV", name: "Я → вакуум" },
  VM: { from: "V", to: "M", sub: "VM", name: "вакуум → материя" },
  MS: { from: "M", to: "S", sub: "MS", name: "материя → вещество" },
  SI: { from: "S", to: "I", sub: "SI", name: "вещество → Я" },
};

const SUB = "₀₁₂₃₄₅₆₇₈₉";

export function subNum(n: number): string {
  return String(n).replace(/\d/g, (d) => SUB[Number(d)] ?? d);
}

export function pairKey(from: string, to: string): string {
  return `${from}|${to}`;
}

function atom(id: string, name: string, mark = ""): Atom {
  return { id, name, mark };
}

function totalLaw(eye: Atom[]): string[] {
  return eye.flatMap((a) => eye.map((b) => pairKey(a.id, b.id)));
}

function scheme(
  spaces: Record<LevelId, Atom[]>,
  rels: Record<RelId, string[]>,
  law?: string[],
): Scheme {
  return { spaces, rels, law: law ?? totalLaw(spaces.I) };
}

/** (a) holds, (c) fails, (b) fails: the chain returns a different mark. */
export function presetForeign(): Scheme {
  return scheme(
    {
      I: [atom("a1", "α₁", "α"), atom("a2", "α₂", "ω")],
      V: [atom("v1", "v₁")],
      M: [atom("m1", "m₁")],
      S: [atom("s1", "s₁")],
    },
    {
      IV: ["a1|v1"],
      VM: ["v1|m1"],
      MS: ["m1|s1"],
      SI: ["s1|a2"],
    },
  );
}

/** (c) without (b): Ω(α₁) = {α₂}, same mark, diagonal empty. */
export function presetLabel(): Scheme {
  return scheme(
    {
      I: [atom("a1", "α₁", "Я"), atom("a2", "α₂", "Я")],
      V: [atom("v1", "v₁")],
      M: [atom("m1", "m₁")],
      S: [atom("s1", "s₁")],
    },
    {
      IV: ["a1|v1"],
      VM: ["v1|m1"],
      MS: ["m1|s1"],
      SI: ["s1|a2"],
    },
  );
}

/** (b): replace the last leg so s₁ returns to α₁. */
export function presetDiagonal(): Scheme {
  return scheme(
    {
      I: [atom("a1", "α₁", "Я"), atom("a2", "α₂", "Я")],
      V: [atom("v1", "v₁")],
      M: [atom("m1", "m₁")],
      S: [atom("s1", "s₁")],
    },
    {
      IV: ["a1|v1"],
      VM: ["v1|m1"],
      MS: ["m1|s1"],
      SI: ["s1|a1"],
    },
  );
}

/** Dead end m₂. Backward pull: D₃={m₁}, D₂={v₁}, D₁={α₁}; α₂ is cut. */
export function presetDeadend(): Scheme {
  return scheme(
    {
      I: [atom("a1", "α₁", "α"), atom("a2", "α₂", "ω")],
      V: [atom("v1", "v₁"), atom("v2", "v₂")],
      M: [atom("m1", "m₁"), atom("m2", "m₂")],
      S: [atom("s1", "s₁")],
    },
    {
      IV: ["a1|v1", "a2|v2"],
      VM: ["v1|m1", "v2|m2"],
      MS: ["m1|s1"],
      SI: ["s1|a2"],
    },
  );
}

/** Every pair allowed. (a) is true everywhere and statistically empty. */
export function presetTotal(): Scheme {
  const I = [atom("a1", "α₁", "Я"), atom("a2", "α₂", "Я")];
  const V = [atom("v1", "v₁"), atom("v2", "v₂")];
  const M = [atom("m1", "m₁"), atom("m2", "m₂")];
  const S = [atom("s1", "s₁"), atom("s2", "s₂")];
  const all = (from: Atom[], to: Atom[]) =>
    from.flatMap((a) => to.map((b) => pairKey(a.id, b.id)));
  return scheme(
    { I, V, M, S },
    {
      IV: all(I, V),
      VM: all(V, M),
      MS: all(M, S),
      SI: all(S, I),
    },
  );
}

/** Transitions reach another state. The law is only the diagonal, so the path is refused. */
export function presetLaw(): Scheme {
  return scheme(
    {
      I: [atom("a1", "α₁", "Я"), atom("a2", "α₂", "Я")],
      V: [atom("v1", "v₁")],
      M: [atom("m1", "m₁")],
      S: [atom("s1", "s₁")],
    },
    {
      IV: ["a1|v1"],
      VM: ["v1|m1"],
      MS: ["m1|s1"],
      SI: ["s1|a2"],
    },
    ["a1|a1", "a2|a2"],
  );
}

export type PresetId = "law" | "label" | "foreign" | "diagonal" | "deadend" | "total";

export const PRESETS: { id: PresetId; title: string; hint: string; build: () => Scheme }[] = [
  {
    id: "law",
    title: "Закон",
    hint: "Λ режет переход",
    build: presetLaw,
  },
  {
    id: "label",
    title: "Та же метка",
    hint: "(c) без (b)",
    build: presetLabel,
  },
  {
    id: "foreign",
    title: "Чужая метка",
    hint: "(a) без (c)",
    build: presetForeign,
  },
  {
    id: "diagonal",
    title: "Диагональ",
    hint: "(b) возврат состояния",
    build: presetDiagonal,
  },
  {
    id: "deadend",
    title: "Тупик",
    hint: "протяжка отсекает α₂",
    build: presetDeadend,
  },
  {
    id: "total",
    title: "Тотальная",
    hint: "(a) без содержания",
    build: presetTotal,
  },
];

export function presetById(id: PresetId): Scheme {
  const found = PRESETS.find((p) => p.id === id);
  return (found ?? PRESETS[0]).build();
}

function has(rel: string[], from: string, to: string): boolean {
  return rel.includes(pairKey(from, to));
}

function imageOf(rel: string[], from: string, codomain: Atom[]): Atom[] {
  return codomain.filter((b) => has(rel, from, b.id));
}

function domainIds(rel: string[], domain: Atom[], codomain: Atom[]): string[] {
  return domain
    .filter((a) => codomain.some((b) => has(rel, a.id, b.id)))
    .map((a) => a.id);
}

/** Preimage R⁻¹(T) = { x | R(x) ∩ T ≠ ∅ }. */
function preimageIds(rel: string[], domain: Atom[], target: Set<string>): string[] {
  return domain
    .filter((a) => {
      for (const key of rel) {
        const [from, to] = key.split("|");
        if (from === a.id && target.has(to)) return true;
      }
      return false;
    })
    .map((a) => a.id);
}

export type Witness = {
  v: Atom;
  m: Atom;
  s: Atom;
  i: Atom;
};

export type AlphaReport = {
  id: string;
  name: string;
  mark: string;
  /** What the four transitions admit, before the law. */
  admitted: Atom[];
  /** R_chain ∩ Λ. */
  omega: Atom[];
  /** (a) after the law */
  alive: boolean;
  /** (c) after the law */
  sameMark: boolean;
  /** (b) after the law */
  sameState: boolean;
  /** Ω_V(α) ∩ dom R_VM ≠ ∅ — first step only, transitions only */
  localJoin: boolean;
  inDomain: boolean;
  witness: Witness | null;
  /** The shown transition path survives Λ. */
  kept: boolean;
};

export type Density = {
  pairs: number;
  possible: number;
  /** Counting-measure share of the complement. */
  excluded: number;
};

export type Report = {
  alphas: AlphaReport[];
  /** D1 ⊂ X_I, D2 ⊂ X_V, D3 ⊂ X_M, D4 ⊂ X_S */
  domains: Record<"D1" | "D2" | "D3" | "D4", string[]>;
  /** Ids of X_I that appear as some element of some Ω. */
  reached: string[];
  /** Boolean matrix of R_chain over X_I, row-major, in space order. */
  chain: boolean[][];
  /** R_chain ∩ Λ, same index order as chain. */
  realized: boolean[][];
  /** Pairs the transitions admit and the law refuses. */
  cutByLaw: number;
  lawTotal: boolean;
  density: Record<RelId, Density>;
  excludedShare: number;
  anyPositiveExclusion: boolean;
  totalChain: boolean;
  counts: { alive: number; sameMark: number; sameState: number; total: number };
  /** dom(R_chain) equals the backward pull D1. */
  pullAgrees: boolean;
  /** (b) ⇒ (c) ⇒ (a) on every α. */
  implicationHolds: boolean;
};

function oneWitness(s: Scheme, alphaId: string, target: Atom): Witness | null {
  const { I, V, M, S } = s.spaces;
  const i = I.find((a) => a.id === target.id);
  if (!i) return null;
  for (const v of V) {
    if (!has(s.rels.IV, alphaId, v.id)) continue;
    for (const m of M) {
      if (!has(s.rels.VM, v.id, m.id)) continue;
      for (const st of S) {
        if (!has(s.rels.MS, m.id, st.id)) continue;
        if (has(s.rels.SI, st.id, i.id)) return { v, m, s: st, i };
      }
    }
  }
  return null;
}

export function analyze(s: Scheme): Report {
  const { I, V, M, S } = s.spaces;
  const d4 = domainIds(s.rels.SI, S, I);
  const d3 = preimageIds(s.rels.MS, M, new Set(d4));
  const d2 = preimageIds(s.rels.VM, V, new Set(d3));
  const d1 = preimageIds(s.rels.IV, I, new Set(d2));
  const d1set = new Set(d1);

  const domVM = new Set(domainIds(s.rels.VM, V, M));

  const chain: boolean[][] = I.map((row) =>
    I.map((col) => oneWitness(s, row.id, col) !== null),
  );
  const law = new Set(s.law ?? totalLaw(I));
  const realized: boolean[][] = I.map((row, r) =>
    I.map((col, c) => chain[r][c] && law.has(pairKey(row.id, col.id))),
  );
  let cutByLaw = 0;
  for (let r = 0; r < I.length; r++) {
    for (let c = 0; c < I.length; c++) {
      if (chain[r][c] && !realized[r][c]) cutByLaw += 1;
    }
  }

  const alphas: AlphaReport[] = I.map((alpha, row) => {
    const admitted = I.filter((_, col) => chain[row][col]);
    const omega = I.filter((_, col) => realized[row][col]);
    const alive = omega.length > 0;
    const sameState = realized[row][row];
    const sameMark = omega.some((i) => i.mark === alpha.mark);
    const locals = imageOf(s.rels.IV, alpha.id, V);
    const localJoin = locals.some((v) => domVM.has(v.id));
    const preferred = chain[row][row] ? alpha : admitted[0];
    const witness = preferred ? oneWitness(s, alpha.id, preferred) : null;
    const kept = preferred ? omega.some((i) => i.id === preferred.id) : false;
    return {
      id: alpha.id,
      name: alpha.name,
      mark: alpha.mark,
      admitted,
      omega,
      alive,
      sameMark,
      sameState,
      localJoin,
      inDomain: d1set.has(alpha.id),
      witness,
      kept,
    };
  });

  const density = {} as Record<RelId, Density>;
  let excludedPairs = 0;
  let possiblePairs = 0;
  for (const id of REL_ORDER) {
    const meta = REL_META[id];
    const from = s.spaces[meta.from];
    const to = s.spaces[meta.to];
    const possible = from.length * to.length;
    const pairs = s.rels[id].filter((key) => {
      const [a, b] = key.split("|");
      return from.some((x) => x.id === a) && to.some((y) => y.id === b);
    }).length;
    const excluded = possible === 0 ? 0 : (possible - pairs) / possible;
    density[id] = { pairs, possible, excluded };
    excludedPairs += possible - pairs;
    possiblePairs += possible;
  }

  const reached = I.filter((i) => chain.some((row) => row[I.indexOf(i)])).map((i) => i.id);
  const domChain = I.filter((_, row) => chain[row].some(Boolean)).map((a) => a.id);
  const pullAgrees =
    domChain.length === d1.length && domChain.every((id) => d1set.has(id));
  const implicationHolds = alphas.every((a) => {
    if (a.sameState && !a.sameMark) return false;
    if (a.sameState && !a.alive) return false;
    if (a.sameMark && !a.alive) return false;
    return true;
  });

  return {
    alphas,
    domains: { D1: d1, D2: d2, D3: d3, D4: d4 },
    reached,
    chain,
    realized,
    cutByLaw,
    lawTotal: I.every((row) => I.every((col) => law.has(pairKey(row.id, col.id)))),
    density,
    excludedShare: possiblePairs === 0 ? 0 : excludedPairs / possiblePairs,
    anyPositiveExclusion: REL_ORDER.some((id) => density[id].excluded > 0),
    totalChain: REL_ORDER.every((id) => density[id].possible > 0 && density[id].excluded === 0),
    counts: {
      alive: alphas.filter((a) => a.alive).length,
      sameMark: alphas.filter((a) => a.sameMark).length,
      sameState: alphas.filter((a) => a.sameState).length,
      total: alphas.length,
    },
    pullAgrees,
    implicationHolds,
  };
}

const PREFIX: Record<LevelId, string> = { I: "α", V: "v", M: "m", S: "s" };

export function addAtom(s: Scheme, level: LevelId): Scheme {
  const list = s.spaces[level];
  if (list.length >= 5) return s;
  const n = list.length + 1;
  const id = `${level}${n}x${Math.random().toString(36).slice(2, 6)}`;
  const name = `${PREFIX[level]}${subNum(n)}`;
  const next: Atom = { id, name, mark: level === "I" ? name : "" };
  return { ...s, spaces: { ...s.spaces, [level]: [...list, next] } };
}

export function removeAtom(s: Scheme, level: LevelId, id: string): Scheme {
  const list = s.spaces[level];
  if (list.length <= 1) return s;
  const spaces = { ...s.spaces, [level]: list.filter((a) => a.id !== id) };
  const rels = { ...s.rels };
  for (const rel of REL_ORDER) {
    rels[rel] = rels[rel].filter((key) => {
      const [a, b] = key.split("|");
      return a !== id && b !== id;
    });
  }
  const law = (s.law ?? totalLaw(s.spaces.I)).filter((key) => {
    const [a, b] = key.split("|");
    return a !== id && b !== id;
  });
  return { spaces, rels, law };
}

export function renameAtom(s: Scheme, level: LevelId, id: string, name: string): Scheme {
  return {
    ...s,
    spaces: {
      ...s.spaces,
      [level]: s.spaces[level].map((a) => (a.id === id ? { ...a, name } : a)),
    },
  };
}

export function setMark(s: Scheme, id: string, mark: string): Scheme {
  return {
    ...s,
    spaces: {
      ...s.spaces,
      I: s.spaces.I.map((a) => (a.id === id ? { ...a, mark } : a)),
    },
  };
}

export function toggleLaw(s: Scheme, from: string, to: string): Scheme {
  const key = pairKey(from, to);
  const cur = s.law ?? totalLaw(s.spaces.I);
  const next = cur.includes(key) ? cur.filter((k) => k !== key) : [...cur, key];
  return { ...s, law: next };
}

export function togglePair(s: Scheme, rel: RelId, from: string, to: string): Scheme {
  const key = pairKey(from, to);
  const cur = s.rels[rel];
  const next = cur.includes(key) ? cur.filter((k) => k !== key) : [...cur, key];
  return { ...s, rels: { ...s.rels, [rel]: next } };
}

/** Homogeneous relative to the transposition of two codomain states. */
export function transpositionHomogeneous(
  s: Scheme,
  rel: RelId,
  leftId: string,
  rightId: string,
): { trivial: boolean; homogeneous: boolean; witness: string | null } {
  if (leftId === rightId) return { trivial: true, homogeneous: true, witness: null };
  const meta = REL_META[rel];
  for (const row of s.spaces[meta.from]) {
    const onL = s.rels[rel].includes(pairKey(row.id, leftId));
    const onR = s.rels[rel].includes(pairKey(row.id, rightId));
    if (onL !== onR) return { trivial: false, homogeneous: false, witness: row.name };
  }
  return { trivial: false, homogeneous: true, witness: null };
}

export function isScheme(value: unknown): value is Scheme {
  if (!value || typeof value !== "object") return false;
  const v = value as Scheme;
  if (!v.spaces || !v.rels) return false;
  for (const level of LEVEL_ORDER) {
    const list = v.spaces[level];
    if (!Array.isArray(list) || list.length < 1 || list.length > 5) return false;
    for (const a of list) {
      if (!a || typeof a.id !== "string" || a.id.includes("|")) return false;
      if (typeof a.name !== "string" || typeof a.mark !== "string") return false;
    }
  }
  for (const rel of REL_ORDER) {
    if (!Array.isArray(v.rels[rel])) return false;
    if (v.rels[rel].some((k) => typeof k !== "string" || !k.includes("|"))) return false;
  }
  if (v.law !== undefined) {
    if (!Array.isArray(v.law)) return false;
    if (v.law.some((k) => typeof k !== "string" || !k.includes("|"))) return false;
  }
  return true;
}

/** Massless two-body criterion used as a local, non-circular rule for R_MS. */
export function masslessInvariant(e1: number, e2: number, thetaRad: number): number {
  return 2 * e1 * e2 * (1 - Math.cos(thetaRad));
}
