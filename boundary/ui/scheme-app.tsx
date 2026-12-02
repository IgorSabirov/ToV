import { useEffect, useMemo, useRef, useState } from "react";
import { Plus, X } from "lucide-react";
import {
  LEVEL_META,
  PRESETS,
  REL_META,
  REL_ORDER,
  addAtom,
  analyze,
  isScheme,
  masslessInvariant,
  presetById,
  removeAtom,
  renameAtom,
  setMark,
  toggleLaw,
  togglePair,
  transpositionHomogeneous,
  type LevelId,
  type PresetId,
  type RelId,
  type Scheme,
} from "@/lib/tov/model";

const STORAGE = "tov-boundary-v1";

function fmt(n: number): string {
  if (!Number.isFinite(n) || Math.abs(n) < 1e-9) return "0";
  return n.toFixed(4).replace(/\.?0+$/, "");
}

function pct(n: number): string {
  return `${Math.round(n * 100)}%`;
}

export function SchemeApp() {
  const [scheme, setScheme] = useState<Scheme>(() => presetById("law"));
  const [preset, setPreset] = useState<PresetId | "custom">("law");
  const [rel, setRel] = useState<RelId>("SI");
  const [selected, setSelected] = useState("a1");
  const [swapL, setSwapL] = useState("");
  const [swapR, setSwapR] = useState("");
  const [e1, setE1] = useState(1);
  const [e2, setE2] = useState(1);
  const [deg, setDeg] = useState(60);
  const hydrated = useRef(false);

  useEffect(() => {
    try {
      const raw = localStorage.getItem(STORAGE);
      if (raw) {
        const parsed = JSON.parse(raw) as {
          scheme?: unknown;
          preset?: string;
          rel?: string;
        };
        if (isScheme(parsed.scheme)) {
          setScheme(parsed.scheme);
          const known = PRESETS.some((p) => p.id === parsed.preset);
          setPreset(parsed.preset === "custom" || known ? (parsed.preset as PresetId | "custom") : "custom");
          if (parsed.rel === "IV" || parsed.rel === "VM" || parsed.rel === "MS" || parsed.rel === "SI") {
            setRel(parsed.rel);
          }
          setSelected(parsed.scheme.spaces.I[0]?.id ?? "a1");
        }
      }
    } catch {
      /* keep the label preset */
    }
    hydrated.current = true;
  }, []);

  useEffect(() => {
    if (!hydrated.current) return;
    localStorage.setItem(STORAGE, JSON.stringify({ scheme, preset, rel }));
  }, [scheme, preset, rel]);

  const report = useMemo(() => analyze(scheme), [scheme]);
  const selectedId = scheme.spaces.I.some((a) => a.id === selected)
    ? selected
    : scheme.spaces.I[0].id;
  const focus = report.alphas.find((a) => a.id === selectedId) ?? report.alphas[0];
  const meta = REL_META[rel];
  const rows = scheme.spaces[meta.from];
  const cols = scheme.spaces[meta.to];
  const colKey = cols.map((c) => c.id).join("|");

  useEffect(() => {
    const ids = colKey.split("|").filter(Boolean);
    if (ids.length >= 2) {
      setSwapL(ids[0] ?? "");
      setSwapR(ids[1] ?? "");
    } else if (ids[0]) {
      setSwapL(ids[0]);
      setSwapR(ids[0]);
    }
  }, [colKey]);

  const symmetry = transpositionHomogeneous(scheme, rel, swapL, swapR);
  const mc = masslessInvariant(e1, e2, (deg * Math.PI) / 180);
  const admitted = mc > 1e-9;

  function edit(next: Scheme) {
    setScheme(next);
    setPreset("custom");
  }

  function load(id: PresetId) {
    const next = presetById(id);
    setScheme(next);
    setPreset(id);
    setSelected(next.spaces.I[0].id);
    setRel(id === "deadend" ? "MS" : id === "diagonal" ? "SI" : "SI");
  }

  const nameOf = (level: LevelId, id: string) =>
    scheme.spaces[level].find((a) => a.id === id)?.name ?? "—";

  return (
    <main className="mx-auto max-w-6xl px-4 py-8 sm:px-6 sm:py-10">
      <header className="mb-8 border-b border-line pb-6">
        <p className="font-mono text-xs tracking-widest text-brass">TOV · РАБОЧАЯ СХЕМА</p>
        <h1 className="mt-2 font-serif text-4xl tracking-tight text-fg sm:text-5xl">
          <span className="italic">Граница</span>
        </h1>
        <p className="mt-3 max-w-2xl text-base text-muted">
          Четыре перехода только допускают пары соседних уровней. Пятый объект — не ещё одна стрелка:
          закон Λ лежит на одном пространстве X<sub>Я</sub>. Реализация — это R_chain ∩ Λ.
        </p>
      </header>

      <section aria-label="Пресеты" className="mb-6 flex flex-wrap gap-2">
        {PRESETS.map((p) => {
          const on = preset === p.id;
          return (
            <button
              key={p.id}
              type="button"
              onClick={() => load(p.id)}
              className={
                "min-h-11 rounded-card border px-3 py-2 text-left transition-colors " +
                (on
                  ? "border-brass bg-brass text-ink"
                  : "border-line bg-surface text-fg hover:border-brass")
              }
            >
              <span className="block text-sm">{p.title}</span>
              <span className={"block text-xs " + (on ? "text-ink" : "text-faint")}>{p.hint}</span>
            </button>
          );
        })}
        {preset === "custom" ? (
          <span className="flex min-h-11 items-center px-1 font-mono text-xs text-brass">правка</span>
        ) : null}
      </section>

      <section aria-label="Содержание замыкания" className="mb-6 overflow-hidden rounded-card border border-line bg-line">
        <dl className="grid grid-cols-2 gap-px sm:grid-cols-4">
          <Stat k="непустое Ω" v={`${report.counts.alive}/${report.counts.total}`} note="(a) цепь жива" />
          <Stat k="возврат метки" v={`${report.counts.sameMark}/${report.counts.total}`} note="(c) та же J" />
          <Stat k="диагональ" v={`${report.counts.sameState}/${report.counts.total}`} note="(b) то же состояние" />
          <Stat k="исключено" v={pct(report.excludedShare)} note="доля пар вне R" />
        </dl>
        <p className="border-t border-line bg-surface px-4 py-3 text-sm text-muted">
          {report.totalChain
            ? "Все четыре отношения тотальны: (a) выполнено и статистически пусто. Содержание держится на исключении положительной доли."
            : report.anyPositiveExclusion
              ? "Хотя бы одно отношение исключает множество положительной считающей меры."
              : "Исключений нет."}
          {report.implicationHolds ? " Импликация (b) ⇒ (c) ⇒ (a) держится." : " Импликация нарушена — ошибка схемы."}
          {report.lawTotal
            ? " Закон Λ тотален: он записан, но ничего не отличает от четырёх переходов."
            : ` Закон срезает ${report.cutByLaw} ${report.cutByLaw === 1 ? "пару" : "пары"}, которые переходы допускают.`}
        </p>
      </section>

      <section aria-label="Цепь каналов" className="mb-6">
        <div className="overflow-x-auto pb-1">
          <div className="flex min-w-max items-stretch gap-1">
            <Plate
              title="Я"
              kicker="α · задающий"
              atoms={scheme.spaces.I}
              mark
              hot={report.domains.D1}
              selected={selectedId}
              onPick={setSelected}
            />
            <RelButton id="IV" active={rel} onPick={setRel} />
            <Plate title="V" kicker="роль меняется" atoms={scheme.spaces.V} hot={report.domains.D2} />
            <RelButton id="VM" active={rel} onPick={setRel} />
            <Plate title="M" kicker="роль меняется" atoms={scheme.spaces.M} hot={report.domains.D3} />
            <RelButton id="MS" active={rel} onPick={setRel} />
            <Plate title="S" kicker="роль меняется" atoms={scheme.spaces.S} hot={report.domains.D4} />
            <RelButton id="SI" active={rel} onPick={setRel} />
            <Plate
              title="Я"
              kicker="ω · реализация"
              atoms={scheme.spaces.I}
              mark
              hot={focus ? focus.omega.map((i) => i.id) : report.reached}
              emphasize={report.reached}
            />
          </div>
        </div>
        <p className="mt-3 max-w-3xl text-sm text-muted">
          Обе пластины Я — одно пространство X<sub>Я</sub>. Слева канал, который задаёт границу;
          справа — канал реализаций. Точка на V, M, S и на левом Я — состояние дожило при обратной
          протяжке. На правом Я точка — элемент Ω после закона.
        </p>
      </section>

      <LawMatrix scheme={scheme} cut={report.cutByLaw} total={report.lawTotal} onToggle={(from, to) => edit(toggleLaw(scheme, from, to))} />

      <div className="grid items-start gap-6 lg:grid-cols-2">
        <section aria-label="Редактор отношения" className="rounded-card border border-line bg-surface p-4 sm:p-5">
          <div className="mb-4 flex flex-wrap items-baseline justify-between gap-2">
            <h2 className="font-serif text-2xl text-fg">
              R<sub className="text-base">{meta.sub}</sub>
              <span className="ml-2 font-serif text-base text-muted">{meta.name}</span>
            </h2>
            <p className="font-mono text-xs text-faint">
              {report.density[rel].pairs}/{report.density[rel].possible} · исключено{" "}
              {pct(report.density[rel].excluded)}
            </p>
          </div>
          <p className="mb-4 text-sm text-muted">
            <span className="text-fg">{LEVEL_META[meta.from].title}</span>
            {" — задающий канал. "}
            <span className="text-fg">{LEVEL_META[meta.to].title}</span>
            {" — ограничиваемый. Пара допустима только вместе: ни один канал не есть граница сам по себе."}
          </p>

          <div className="overflow-x-auto">
            <table className="border-separate border-spacing-1">
              <thead>
                <tr>
                  <th className="w-16" />
                  {cols.map((c) => (
                    <th key={c.id} className="px-1 pb-1 text-center font-mono text-xs font-normal text-muted">
                      {c.name}
                    </th>
                  ))}
                </tr>
              </thead>
              <tbody>
                {rows.map((row) => (
                  <tr key={row.id}>
                    <th className="pr-2 text-right font-mono text-xs font-normal text-muted">{row.name}</th>
                    {cols.map((col) => {
                      const on = scheme.rels[rel].includes(`${row.id}|${col.id}`);
                      const diag = meta.from === "I" && meta.to === "I" && row.id === col.id;
                      return (
                        <td key={col.id}>
                          <button
                            type="button"
                            aria-pressed={on}
                            aria-label={`${row.name}, ${col.name}: ${on ? "допустимо" : "исключено"}`}
                            onClick={() => edit(togglePair(scheme, rel, row.id, col.id))}
                            className={
                              "flex size-11 items-center justify-center rounded-md font-mono text-xs transition-colors " +
                              (on ? "bg-brass text-ink" : "bg-raised text-faint") +
                              (diag ? " ring-1 ring-brass ring-inset" : "")
                            }
                          >
                            {on ? "1" : "0"}
                          </button>
                        </td>
                      );
                    })}
                  </tr>
                ))}
              </tbody>
            </table>
          </div>

          <div className="mt-5 grid gap-4 sm:grid-cols-2">
            <AtomList
              level={meta.from}
              scheme={scheme}
              onEdit={edit}
              showMark={meta.from === "I"}
            />
            {meta.to !== meta.from ? (
              <AtomList level={meta.to} scheme={scheme} onEdit={edit} showMark={meta.to === "I"} />
            ) : null}
          </div>

          <div className="mt-5 border-t border-line pt-4">
            <h3 className="text-sm text-fg">Однородность относительно транспозиции</h3>
            <p className="mt-1 text-sm text-muted">
              Граничное условие однородно относительно g, если перестановка состояний столбца сохраняет предикат допустимости.
              Это симметрия граничного условия, не объекта. Тотальность отношения — отдельное свойство.
            </p>
            {cols.length < 2 ? (
              <p className="mt-2 text-sm text-faint">В столбце одно состояние — группа тривиальна.</p>
            ) : (
              <div className="mt-3 flex flex-wrap items-center gap-2">
                <SelectAtoms atoms={cols} value={swapL} onChange={setSwapL} label="левый образ g" />
                <span className="font-mono text-xs text-faint">↔</span>
                <SelectAtoms atoms={cols} value={swapR} onChange={setSwapR} label="правый образ g" />
                <span
                  className={
                    "font-mono text-xs " +
                    (symmetry.trivial || symmetry.homogeneous ? "text-brass" : "text-clay")
                  }
                >
                  {symmetry.trivial
                    ? "g = id"
                    : symmetry.homogeneous
                      ? "однородно"
                      : `структурировано · строка ${symmetry.witness}`}
                </span>
              </div>
            )}
          </div>
        </section>

        <section aria-label="Замыкания" className="flex flex-col gap-3">
          <div className="rounded-card border border-line bg-surface px-4 py-3">
            <h2 className="font-serif text-xl text-fg">Три замыкания</h2>
            <p className="mt-1 font-mono text-xs leading-relaxed text-muted">
              R_chain = R_SI ∘ R_MS ∘ R_VM ∘ R_IV ⊆ X_Я × X_Я
            </p>
          </div>
          {report.alphas.map((a) => (
            <article
              key={a.id}
              className={
                "rounded-card border bg-surface p-4 " +
                (a.id === selectedId ? "border-brass" : "border-line")
              }
            >
              <button type="button" onClick={() => setSelected(a.id)} className="flex w-full items-baseline justify-between gap-3 text-left">
                <span className="font-mono text-lg text-fg">{a.name}</span>
                <span className="font-mono text-xs text-muted">J = {a.mark || "—"}</span>
              </button>
              <p className="mt-2 font-mono text-sm text-fg">
                переходы {a.admitted.length ? a.admitted.map((i) => i.name).join(", ") : "∅"}
                {" → Λ "}
                {a.omega.length ? a.omega.map((i) => i.name).join(", ") : "∅"}
              </p>
              <div className="mt-3 flex flex-wrap gap-2">
                <Flag on={a.alive} text="(a) цепь" />
                <Flag on={a.sameMark} text="(c) метка" />
                <Flag on={a.sameState} text="(b) состояние" />
              </div>
              {a.witness ? (
                <p className="mt-3 font-mono text-xs leading-relaxed text-muted">
                  {a.name} → {a.witness.v.name} → {a.witness.m.name} → {a.witness.s.name} → {a.witness.i.name}
                  {a.kept ? "" : " · закон не принимает"}
                </p>
              ) : null}
              {a.localJoin && !a.inDomain ? (
                <p className="mt-2 text-sm text-clay">
                  Локальный стык Ω_V ∩ dom R_VM непуст, но α не входит в D₁: тупик дальше по цепи.
                </p>
              ) : null}
              {!a.localJoin ? (
                <p className="mt-2 text-sm text-muted">Первый стык уже пуст.</p>
              ) : null}
            </article>
          ))}

          <div className="overflow-x-auto rounded-card border border-line bg-surface p-4">
            <h3 className="mb-3 text-sm text-fg">R_chain ∩ Λ</h3>
            <table className="border-separate border-spacing-1">
              <thead>
                <tr>
                  <th className="w-12" />
                  {scheme.spaces.I.map((c) => (
                    <th key={c.id} className="px-1 text-center font-mono text-xs font-normal text-muted">
                      {c.name}
                    </th>
                  ))}
                </tr>
              </thead>
              <tbody>
                {scheme.spaces.I.map((row, r) => (
                  <tr key={row.id}>
                    <th className="pr-2 text-right font-mono text-xs font-normal text-muted">{row.name}</th>
                    {scheme.spaces.I.map((col, c) => {
                      const admitted = report.chain[r][c];
                      const kept = report.realized[r][c];
                      const diag = r === c;
                      return (
                        <td key={col.id}>
                          <span
                            className={
                              "flex size-11 items-center justify-center rounded-md font-mono text-xs " +
                              (kept
                                ? "bg-brass text-ink"
                                : admitted
                                  ? "bg-clay text-ink"
                                  : "bg-raised text-faint") +
                              (diag ? " ring-1 ring-brass ring-inset" : "")
                            }
                          >
                            {kept ? "1" : admitted ? "Λ" : "0"}
                          </span>
                        </td>
                      );
                    })}
                  </tr>
                ))}
              </tbody>
            </table>
            <p className="mt-3 text-xs text-faint">
              Латунь — пара пережила закон. Глина — четыре перехода её допускают, Λ отказывает. Диагональ — точное возвращение к тому же состоянию; её наличие не предполагается.
            </p>
          </div>
        </section>
      </div>

      <section aria-label="Обратная протяжка" className="mt-6 rounded-card border border-line bg-surface p-4 sm:p-5">
        <h2 className="font-serif text-2xl text-fg">Обратная протяжка областей</h2>
        <p className="mt-1 max-w-3xl text-sm text-muted">
          dom(S ∘ R) = R⁻¹(dom S). Вопросы совместимости и непустого замыкания — эта процедура, не открытая задача.
        </p>
        <ol className="mt-4 grid gap-3 sm:grid-cols-2 lg:grid-cols-4">
          <Pull
            k="D₄"
            eq="dom R_SI"
            names={report.domains.D4.map((id) => nameOf("S", id))}
          />
          <Pull
            k="D₃"
            eq="R_MS⁻¹(D₄)"
            names={report.domains.D3.map((id) => nameOf("M", id))}
          />
          <Pull
            k="D₂"
            eq="R_VM⁻¹(D₃)"
            names={report.domains.D2.map((id) => nameOf("V", id))}
          />
          <Pull
            k="D₁"
            eq="R_IV⁻¹(D₂)"
            names={report.domains.D1.map((id) => nameOf("I", id))}
          />
        </ol>
      </section>

      <section aria-label="Локальный критерий" className="mt-6 grid gap-6 lg:grid-cols-2">
        <div className="rounded-card border border-line bg-surface p-4 sm:p-5">
          <h2 className="font-serif text-2xl text-fg">Локальный критерий</h2>
          <p className="mt-2 text-sm text-muted">
            Отношение задаётся здесь, без ссылки на замыкание цепи — иначе круг. Для двух безмассовых составляющих:
          </p>
          <p className="mt-3 font-mono text-sm leading-relaxed text-fg">
            {"M²c⁴ = 2 E₁ E₂ (1 − cos θ) > 0 ⇔ θ ≠ 0"}
          </p>
          <div className="mt-4 grid gap-4">
            <Slider label="E₁" min={0} max={5} step={0.1} value={e1} onChange={setE1} />
            <Slider label="E₂" min={0} max={5} step={0.1} value={e2} onChange={setE2} />
            <Slider label="θ°" min={0} max={180} step={1} value={deg} onChange={setDeg} />
          </div>
          <p className="mt-4 font-mono text-lg text-fg">
            {fmt(mc)}{" "}
            <span className={admitted ? "text-brass" : "text-clay"}>
              {admitted ? "допустимо" : "исключено"}
            </span>
          </p>
          <p className="mt-2 text-sm text-muted">
            {e1 === 0 || e2 === 0
              ? "Нулевая энергия гасит инвариант при любом угле: исключение имеет положительную меру, но критерий вырожден."
              : admitted
                ? "Точка допустима. Само исключение θ = 0 — множество меры нуль: отношение содержательно как множество и почти пусто как вероятность."
                : "θ = 0 исключён, и это множество меры нуль на окружности. Для статистического содержания цепи нужно исключение положительной меры."}
          </p>
        </div>

        <div className="rounded-card border border-line bg-surface p-4 sm:p-5">
          <h2 className="font-serif text-2xl text-fg">Что не отождествлять</h2>
          <ul className="mt-3 space-y-3 text-sm">
            <Li k="Граничное" v="ограничивает допустимые пары состояний двух каналов." />
            <Li k="Начальное" v="фиксирует исходное состояние. Здесь это не оно." />
            <Li k="Динамический закон" v="задаёт изменение. Цепь его не вводит." />
          </ul>
          <div className="mt-5 border-t border-line pt-4 text-sm text-muted">
            <p>Открытым остаётся не алгоритм замыкания, а вопрос 1: какие R физически допустимы.</p>
            <p className="mt-2">
              Я_α и Я_ω — разные граничные роли. Их можно представить одним носителем X_Я, но тождество состояний не предполагается: оно проверяется отдельно по диагонали R_chain.
            </p>
          </div>
        </div>
      </section>

      <footer className="mt-8 border-t border-line pt-4 font-mono text-xs text-faint">
        Граничное ≠ начальное условие ≠ динамический закон.
      </footer>
    </main>
  );
}

function LawMatrix({
  scheme,
  cut,
  total,
  onToggle,
}: {
  scheme: Scheme;
  cut: number;
  total: boolean;
  onToggle: (from: string, to: string) => void;
}) {
  const pairs = new Set(
    scheme.law ??
      scheme.spaces.I.flatMap((a) => scheme.spaces.I.map((b) => `${a.id}|${b.id}`)),
  );
  return (
    <section aria-label="Закон" className="mb-6 rounded-card border border-line bg-surface p-4 sm:p-5">
      <div className="mb-3 flex flex-wrap items-baseline justify-between gap-2">
        <h2 className="font-serif text-2xl text-fg">
          Λ <span className="text-base text-muted">закон на X_Я</span>
        </h2>
        <p className="font-mono text-xs text-faint">{total ? "тотален" : `срезано ${cut}`}</p>
      </div>
      <p className="mb-4 max-w-3xl text-sm text-muted">
        Это не пятый переход и не R_SI. Четыре R связывают разные уровни. Закон связывает два канала одного Я.
        Пара композиции остаётся только если она есть и в Λ.
      </p>
      <div className="overflow-x-auto">
        <table className="border-separate border-spacing-1">
          <thead>
            <tr>
              <th className="w-16" />
              {scheme.spaces.I.map((c) => (
                <th key={c.id} className="px-1 pb-1 text-center font-mono text-xs font-normal text-muted">
                  {c.name}
                </th>
              ))}
            </tr>
          </thead>
          <tbody>
            {scheme.spaces.I.map((row) => (
              <tr key={row.id}>
                <th className="pr-2 text-right font-mono text-xs font-normal text-muted">{row.name}</th>
                {scheme.spaces.I.map((col) => {
                  const on = pairs.has(`${row.id}|${col.id}`);
                  return (
                    <td key={col.id}>
                      <button
                        type="button"
                        aria-pressed={on}
                        aria-label={`закон ${row.name}, ${col.name}: ${on ? "принят" : "исключён"}`}
                        onClick={() => onToggle(row.id, col.id)}
                        className={
                          "flex size-11 items-center justify-center rounded-md font-mono text-xs transition-colors " +
                          (on ? "bg-brass text-ink" : "bg-raised text-faint") +
                          (row.id === col.id ? " ring-1 ring-brass ring-inset" : "")
                        }
                      >
                        {on ? "1" : "0"}
                      </button>
                    </td>
                  );
                })}
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </section>
  );
}

function Stat({ k, v, note }: { k: string; v: string; note: string }) {
  return (
    <div className="bg-surface px-4 py-4">
      <dt className="text-xs text-faint">{k}</dt>
      <dd className="mt-1 font-mono text-2xl text-brass">{v}</dd>
      <dd className="mt-1 text-xs text-muted">{note}</dd>
    </div>
  );
}

function Plate({
  title,
  kicker,
  atoms,
  hot,
  mark,
  selected,
  emphasize,
  onPick,
}: {
  title: string;
  kicker: string;
  atoms: { id: string; name: string; mark: string }[];
  hot: string[];
  mark?: boolean;
  selected?: string;
  emphasize?: string[];
  onPick?: (id: string) => void;
}) {
  const hotSet = new Set(hot);
  const emp = new Set(emphasize ?? []);
  return (
    <div className="w-36 shrink-0 rounded-card border border-line bg-surface">
      <div className="border-b border-line px-3 py-2">
        <div className="font-mono text-sm text-fg">{title}</div>
        <div className="text-xs text-faint">{kicker}</div>
      </div>
      <ul className="py-1">
        {atoms.map((a) => {
          const on = hotSet.has(a.id);
          const picked = selected === a.id;
          const body = (
            <>
              <span className={"size-2 shrink-0 rounded-full " + (on ? "bg-brass" : "bg-line")} />
              <span className={"font-mono text-sm " + (on || emp.has(a.id) ? "text-fg" : "text-faint")}>
                {a.name}
                {mark ? <span className="text-faint"> {a.mark}</span> : null}
              </span>
            </>
          );
          return (
            <li key={a.id}>
              {onPick ? (
                <button
                  type="button"
                  onClick={() => onPick(a.id)}
                  className={
                    "flex min-h-11 w-full items-center gap-2 px-3 text-left " +
                    (picked ? "bg-raised" : "")
                  }
                >
                  {body}
                </button>
              ) : (
                <div className="flex min-h-11 items-center gap-2 px-3">{body}</div>
              )}
            </li>
          );
        })}
      </ul>
    </div>
  );
}

function RelButton({
  id,
  active,
  onPick,
}: {
  id: RelId;
  active: RelId;
  onPick: (id: RelId) => void;
}) {
  const on = active === id;
  return (
    <button
      type="button"
      onClick={() => onPick(id)}
      aria-pressed={on}
      className={
        "flex w-14 shrink-0 flex-col items-center justify-center gap-1 self-center rounded-card border px-1 py-3 " +
        (on ? "border-brass bg-brass text-ink" : "border-line bg-bg text-muted")
      }
    >
      <span className="font-mono text-xs">
        R<sub>{REL_META[id].sub}</sub>
      </span>
    </button>
  );
}

function AtomList({
  level,
  scheme,
  onEdit,
  showMark,
}: {
  level: LevelId;
  scheme: Scheme;
  onEdit: (s: Scheme) => void;
  showMark: boolean;
}) {
  const meta = LEVEL_META[level];
  const list = scheme.spaces[level];
  return (
    <div>
      <div className="mb-2 flex items-center justify-between gap-2">
        <h3 className="text-sm text-fg">
          {meta.title}
          <span className="ml-2 font-mono text-xs text-faint">{meta.space}</span>
        </h3>
        <button
          type="button"
          aria-label={`Добавить состояние в ${meta.title}`}
          disabled={list.length >= 5}
          onClick={() => onEdit(addAtom(scheme, level))}
          className="flex size-11 items-center justify-center rounded-md border border-line text-fg disabled:text-faint"
        >
          <Plus className="size-4" aria-hidden />
        </button>
      </div>
      <ul className="space-y-2">
        {list.map((a) => (
          <li key={a.id} className="flex items-center gap-2">
            <input
              value={a.name}
              aria-label={`Имя ${a.name}`}
              onChange={(e) => onEdit(renameAtom(scheme, level, a.id, e.target.value))}
              className="h-11 min-w-0 flex-1 rounded-md border border-line bg-raised px-2 font-mono text-sm text-fg"
            />
            {showMark ? (
              <input
                value={a.mark}
                aria-label={`Метка ${a.name}`}
                onChange={(e) => onEdit(setMark(scheme, a.id, e.target.value))}
                className="h-11 w-16 rounded-md border border-line bg-raised px-2 font-mono text-sm text-fg"
              />
            ) : null}
            <button
              type="button"
              aria-label={`Убрать ${a.name}`}
              disabled={list.length <= 1}
              onClick={() => onEdit(removeAtom(scheme, level, a.id))}
              className="flex size-11 items-center justify-center rounded-md border border-line text-muted disabled:text-faint"
            >
              <X className="size-4" aria-hidden />
            </button>
          </li>
        ))}
      </ul>
    </div>
  );
}

function SelectAtoms({
  atoms,
  value,
  onChange,
  label,
}: {
  atoms: { id: string; name: string }[];
  value: string;
  onChange: (id: string) => void;
  label: string;
}) {
  return (
    <select
      aria-label={label}
      value={value}
      onChange={(e) => onChange(e.target.value)}
      className="h-11 rounded-md border border-line bg-raised px-2 font-mono text-sm text-fg"
    >
      {atoms.map((a) => (
        <option key={a.id} value={a.id}>
          {a.name}
        </option>
      ))}
    </select>
  );
}

function Flag({ on, text }: { on: boolean; text: string }) {
  return (
    <span
      className={
        "inline-flex min-h-8 items-center rounded-full border px-2.5 font-mono text-xs " +
        (on ? "border-brass text-brass" : "border-line text-faint")
      }
    >
      {text}
    </span>
  );
}

function Pull({ k, eq, names }: { k: string; eq: string; names: string[] }) {
  return (
    <li className="rounded-md border border-line bg-raised px-3 py-3">
      <div className="font-mono text-sm text-brass">{k}</div>
      <div className="font-mono text-xs text-faint">{eq}</div>
      <div className="mt-2 font-mono text-sm text-fg">{names.length ? names.join(", ") : "∅"}</div>
    </li>
  );
}

function Slider({
  label,
  min,
  max,
  step,
  value,
  onChange,
}: {
  label: string;
  min: number;
  max: number;
  step: number;
  value: number;
  onChange: (n: number) => void;
}) {
  return (
    <label className="grid grid-cols-[3rem_1fr_3rem] items-center gap-3 text-sm">
      <span className="font-mono text-muted">{label}</span>
      <input
        type="range"
        min={min}
        max={max}
        step={step}
        value={value}
        onChange={(e) => onChange(Number(e.target.value))}
      />
      <span className="text-right font-mono text-fg">{fmt(value)}</span>
    </label>
  );
}

function Li({ k, v }: { k: string; v: string }) {
  return (
    <li className="grid grid-cols-[7.5rem_1fr] gap-2">
      <span className="text-brass">{k}</span>
      <span className="text-muted">{v}</span>
    </li>
  );
}
