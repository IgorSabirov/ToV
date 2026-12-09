# Направления и пакеты

| Направление | Основная роль | Пакет |
|---|---|---|
| [Q-01 · Dynamic gauge fields, confinement and node thermodynamics](questions/Q-01.md) | физический механизм | A |
| [Q-02 · Gauge covariance of transport and Wilson loops](questions/Q-02.md) | структурное свойство | A |
| [Q-03 · Continuum expansion and scaling](questions/Q-03.md) | метод представления | B |
| [Q-04 · Physical effects versus fixed-background artefacts](questions/Q-04.md) | поперечное ограничение | B |
| [Q-05 · Zero modes, index, chirality and topological protection](questions/Q-05.md) | структурное свойство | C |
| [Q-06 · Fermionization](questions/Q-06.md) | метод представления | C |
| [Q-07 · Spectra and determinant formulae](questions/Q-07.md) | спектральный анализ | D |
| [Q-08 · Solitons, electron fractionalization and Lieb's theorem](questions/Q-08.md) | физическое явление | C |
| [Q-09 · Mass preconditioning and centre-vortex dynamics](questions/Q-09.md) | вычислительный метод | A |

Пакет E ведёт три отдельные подготовки — BH1, BBN и CMB. В пакете D Q07 моделирует именованный оператор и передаёт Q10 проверенные уровни и отношения частот. [Модель и ход расчёта](experiments/EXP-q07-sol-spectrum/MODEL.md) · [зарегистрированный вход Q10](closure/Q10.json). Каноническое распределение и зависимости хранятся в [program.json](architecture/program.json). Для зависимости фиксируются производитель, потребитель, объект, версия, требуемые свойства и запасной путь. На старте обязательных межпакетных зависимостей не зарегистрировано.

| Кластер | Общие объекты |
|---|---|
| C1 · Калибровка и решётка | Петли Вильсона и Полякова, мера Хаара, центр |
| C2 · Графы и дискретная геометрия | F, именованные состояния, порты, причинный порядок |
| C3 · Квантовая геометрия | Спиновые сети, площадь, объём, связи |
| C4 · Спектр и операторы | L, Ω, детерминанты, редукции |
| C5 · Материя и топология | Индекс, киральность, солитоны, теорема Либа |
| C6 · Материальные реализации | Фотонные, атомные, графеновые и ядерные подготовки |
| C7 · Тепло и космологические проверки | BH1, CCC, BBN, CMB |
| C8 · Гравитационные наблюдаемые | Часы, возмущения, отклик детектора |

Кластер задаёт общую исследовательскую задачу. Восемь паспортов содержат также текущее наполнение и границы. Направленный интерфейс фиксирует проверяемый переход. При нескольких переходах между одной парой сохраняются все записи. В указателе 9×9 пустая клетка означает `UNASSESSED`. Принадлежность к одному кластеру сама по себе ребра не создаёт. [Реестр E](architecture/interfaces.json) · [Указатель H](hypotheses/index.json) · [H-MIRROR и расчёты Mirror Twin Higgs](closure/MIRROR_TWIN_HIGGS.md) · [Q10](closure/README.md).
