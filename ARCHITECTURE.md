# Контракт ToV

Научная запись движется от объекта и структуры к механизму, наблюдаемой и независимой проверке. Пропуск отмечается причиной и требуемым свидетельством. Девять вопросов могут развиваться параллельно. Для нового направления требуется установить, почему существующий Q или направленный интерфейс его не покрывают.

[Паспорта вопросов](catalog/questions.json) задают роль, выход, границу вывода, конкретную подготовку и следующий тест. [Кластеры, пакеты и словари](architecture/program.json), [интерфейсы](architecture/interfaces.json) и [Q10](closure/Q10.json) имеют разные типы записей. Статусы math, physics, execution, review и admission независимы. В Stage I термин ESTABLISHED_IN_SCOPE описывает ограниченное математическое утверждение, зафиксированное в источнике. Для NO_GO указывается опровергаемая импликация. Научный допуск оформляется решением по одному утверждению с отдельными математическим и физическим основаниями. Автоматические проверки записывают только технический результат.

Пустой интерфейс имеет состояние UNASSESSED. NO_INTERFACE_FOUND требует описания проведённого поиска. NO_GO требует условий и области. MATHEMATICAL, CONDITIONAL_PHYSICAL и PHYSICAL относятся к содержанию направленного перехода. Для физического утверждения предъявляются объект, структура, механизм, наблюдаемая, независимая проверка и решение рецензента. Гипотезы живут в H до появления собственного свидетельства.

Стабильные ID включают Q-01…Q-09, C1…C8, IF-, H-, SRC-, PRP-, OP-, CLM-, EXP-, RUN-. Для архивных R и PR указываются репозиторий, точный commit и путь. У повторного номера различают пути и подготовку.

## Atomic claims
One claim contains one bounded statement, assumptions, domain, units, status rationale, supporting/contradicting evidence, non-conclusions and next discriminating test. A theorem, numerical check, paper, execution and physical interpretation are different evidence types.

## Operator contract
Every operator states: state space/dimension; domain/codomain; exact matrix/action; basis order; sign and phase conventions; boundary conditions; units; adjoint/symmetry/self-adjointness or unitarity conditions; spectral variable; mapping to reported observable; multiplicities; limiting cases and independent checks.

Example: if `A = c I - B`, then `lambda_A = c - z_B`. A polynomial in `z_B` cannot be compared directly to eigenvalues of `A`. Store and test the mapping.

## Preparation, experiment, result
A preparation describes reusable prior work. An experiment is a frozen discriminating protocol. A result is one immutable analytical derivation or execution. Never claim a new execution in a preparation summary without a run record.

Each run pins source commit, code/config/data hashes, environment, command, seed, resources, timestamps, exit status, stdout/stderr and diagnostics. Preserve failures; reruns receive new IDs.


## Реализация и единицы

Заполняются степени свободы, возбуждения, наблюдаемые и статус реализации. Субстрат появляется только при требовании модели. NOT_IDENTIFIED оставляет физическое толкование открытым. Независимые оси и условия их заполнения приведены в [классификаторе](catalog/scale-model.md).

## HTML and AI retrieval
Markdown/YAML/JSON plus code and run artefacts are canonical. HTML is generated, never hand-edited. Build metadata must state commit, timestamp, manifest digest, record counts and truncation. Readers enter through the [topic guide](START_HERE.md) or the [ID index](catalog/index.json). The index holds paths and declared references. Scientific statements, status and evidence live in their canonical records. Source coverage and unallocated material are recorded in [intake](catalog/intake.json).

## CI gates
Validate schemas, unique IDs, relation targets, local paths, hash syntax and recompute hashes when bytes are available. Check claims have scope/status/evidence or explicit open rationale; runs have immutable inputs; numerical tests cover degeneracies, thresholds, complex phases, multiplicities and conditioning. CI PASS is repository integrity, not scientific acceptance.
