# Донорские задачи по гравитации

Перечень подготовок из раннего проекта. Их роль определяется [паспортом Q10](README.md).

## Доноры пространственной геометрии

Для появления поперечного хода сравниваются Quantum Graphity и лабораторные синтетические измерения. Конн и причинные множества дают независимые процедуры определения расстояния. Редже и квантовые многогранники задают тест общей грани, CDT и Sol — масштаб и кривизну, радар и нулевая оптика — показание прибора. [18 карточек с исходными предпосылками, первоисточниками и проверками переноса](SPACE_DONORS.md) · [Авторские репозитории, независимые расчёты и данные](SPACE_DONOR_REPOSITORIES.md).

## Legacy preparation families
LQG spin networks/intertwiners, canonical constraints and volume operators; covariant spin-foam amplitudes and sl2cfoam-next; IsingCauset joint measure of matter and causal order; 2D CDT ensembles; Serbian piecewise-flat geometry; ADD/R130 graph rewrites and R132/R133 transport; BH1/Hawking–Page thermodynamics and finite-SU(3) sphere integral; CCC+TL clocks and tensor transformations; Weinberg neutrino damping and GW response; BBN/CMB/FIRAS and PTA/LVK interfaces.

## Six subproblems
1. Quantum geometry states and dynamics.
2. Discrete geometry, causal order and joint matter/geometry measures.
3. Backreaction of energy, pressure and stress on geometry.
4. Continuum and semiclassical limits; recovery or controlled modification of GR.
5. Physical clocks, tensor perturbations and gravitational waves.
6. Black-hole thermodynamics and cosmological observables.

## Initial experiments
G0 pin donors, licences, commits and reference data; reproduce declared normalization checks.
G1 reproduce LQG dipole state, intertwiner basis and volume/area or scalar-product checks.
G2 distinguish canonical constraint action from graph rewrite; compare one geometric observable under explicit mapping to ADD.
G3 compare matter-off/matter-on geometry ensembles in IsingCauset/CDT or a declared hybrid; retain original donor measure as control.
G4 define a discrete-to-continuum map and test a weak-field/semiclassical benchmark.
G5 derive tensor source correlator, propagation and detector response before claiming a GW spectrum.

## Required contracts
Geometry state space and measure; gauge and matter variables; action/constraints; energy-momentum definition; exchange law; physical time/clock; units and dimensional calibration; continuum scaling; gauge/diffeomorphism constraints; observables and detector map.

## Non-conclusions
No unified action is selected. LQG, CDT, IsingCauset, spectral geometry and ADD are not presumed equivalent. A spin-network donor is not a reproduced ToV result. BH1 equilibrium thermodynamics is not collapse or radiation. Isotropic energy density does not determine a tensor GW source. 2D CDT is not 4D spacetime.

## Legacy anchors
R130–R140; R135; R141/R143/R149/R150; issue #124; legacy GRAVITY_REVIEW and loop-gravity DONORS.

<a id="matter-optics"></a>

## Какие расчёты связывают материю с геометрией и часами

Указаны постановки и направления передачи данных, проверенные по снимку vm-lab `9f57d11`. Для нового прогона CCC входами служат уравнение состояния эффективной жидкости и нормировка фона. Оптика получает из них скаляр $R_{kk}$ вдоль заранее определённого метрического луча. Каждой из остальных строк требуется собственный закон, чтобы получить такие же входы из физического состояния. [Новый расчёт](CCC_NULL_OPTICS.md) · [архивные каталоги](https://github.com/IgorSabirov/vm-lab/tree/9f57d11a156bdccf9baeebb288989b3c75938ae1/analysis).

| Подготовка | Геометрия, время и вещество | Что действительно передаётся |
|---|---|---|
| CCC+TL | $A=af$, $d\tau=fdt$, $E=\epsilon/f^2$, $P=p/f^2$. При общем множителе $1/f$ в скоростях и охлаждении сохраняется $dY/dT$. | 12 ноября проверена фоновая алгебра, 13 ноября — дрейф. В новом опыте рассчитываются $R_{kk}$ и размер пучка. Закон $f$ задан. [Алгебра](https://github.com/IgorSabirov/vm-lab/blob/9f57d11a156bdccf9baeebb288989b3c75938ae1/analysis/CCC_TL_REVIEW_20261112/REPORT.md) · [дрейф](https://github.com/IgorSabirov/vm-lab/blob/9f57d11a156bdccf9baeebb288989b3c75938ae1/analysis/CCC_BBN_DRIFT_20261113/REPORT.md) |
| PRIMAT/LINX → CLASS | Две сети получают одинаковую табличную историю $a(t),t$ для парного расчёта. Сохранённый $H$ вычислен из этой таблицы. В 17 парных задачах рассчитаны выходы ядер, затем сделано шесть прогонов CLASS. | Для общей базы $Y_p=0.247248769$ и $0.247248293$, $10^5\,D/H=2.436484768$ и $2.436484808$. В CLASS переданы гелий в массовой конвенции CMB и параметры радиации соответствующего сценария. $N_{\rm eff}$ задаёт радиационный бюджет и перенос между эпохами, одно обилие гелия не определяет его. Совместная эволюция обилий с обратным обновлением входного $a(t)$ в этом опыте отсутствует. [Парный прогон 20 ноября](https://github.com/IgorSabirov/vm-lab/blob/9f57d11a156bdccf9baeebb288989b3c75938ae1/analysis/PRIMAT_LINX_BBN_BRIDGE_20261117/PAIRED_RUN_20261120.md) |
| ADD/R130, контактная энергия и $H_X$ | Шаг перестраивает кольцо и конфигурацию частиц. В C1 число частиц сохраняется. Длина кольца и ориентированный функционал слова безразмерны. | Функционал рёбер различает пару R131/R132. В последующей эффективной модели при $\beta J=1$ получено $\tau_X\Gamma_0=1.265776$. Штатный R130 переносит занятые радиационные биты, сохраняя их число. Для эффективного $H_X$ получена совместная цена параллельных слияний и построен обратимый обмен на одном отмеченном контакте. У Глаубера переходы меняют сохраняемый R130 заряд. Размерная $\Gamma_0$ открыта. [Расчёт на портах](ADD_PORT_ENERGY.md). Мост в BBN помечен `PHYSICAL_EMBEDDING_OPEN`. [Мост](https://github.com/IgorSabirov/vm-lab/blob/9f57d11a156bdccf9baeebb288989b3c75938ae1/analysis/R130_BH1_BBN_CONNECTION_20261117/REPORT.md) · [энергия рёбер](https://github.com/IgorSabirov/vm-lab/blob/9f57d11a156bdccf9baeebb288989b3c75938ae1/analysis/ADD_LOCAL_EDGE_ENERGY_20261120/REPORT.md) · [релаксация в эффективном $H_X$](https://github.com/IgorSabirov/vm-lab/blob/9f57d11a156bdccf9baeebb288989b3c75938ae1/analysis/HX_ADD_CONTACT_MODEL_20261120/REPORT.md) |
| BH1 и свободная SU(3) | Радиус сферы $R$ и температура — параметры конечного равновесного ансамбля. Получены $T_*R=0.72361$, $S/k_B=7.667$. | В отдельном трёхуровневом контроле $E\mapsto fE$, $\beta\mapsto\beta/f$ сохраняют $S/k_B=1.55753$, а изменение одного уровня даёт $1.50917$. Временной ход конверсии и отождествление кольца с радиусом открыты. [Протокол 19 ноября](https://github.com/IgorSabirov/vm-lab/blob/9f57d11a156bdccf9baeebb288989b3c75938ae1/analysis/ADD_BH1_CCC_PENROSE_20261119/REPORT.md) |
| HP-баланс | При $\rho_X=G_{\rm HP}/R^4$, $H_a=\dot a/a$, $H_R=\dot R/R$ и $\Theta=-\rho_X+3p_X$ выполняется $Q_X=\dot G_{\rm HP}/R^4+4(H_a-H_R)\rho_X+H_a\Theta$. | Несовпадение расширений оставляет дополнительный геометрический член. Его исчезновение при $H_a=H_R$ и нулевом следе восстанавливает сокращённую формулу. Другие члены могут его компенсировать, поэтому $H_a\ne H_R$ само по себе не доказывает $Q_X\ne0$. Разбиение обмена по фотонам и нейтрино требует микрофизики. [Баланс](https://github.com/IgorSabirov/vm-lab/blob/9f57d11a156bdccf9baeebb288989b3c75938ae1/analysis/HP_BRANCH_BALANCE_REVIEW_20261115/REPORT.md) |
| Мейсснер–Пенроуз | Конформная граница и отношение интервалов задают угловую кинематику с внешним $H_\Lambda$. | В архиве проверена часть табличных направлений пятен и геометрия углового масштаба. История $T_{\mu\nu}$ вдоль выбранного луча в этом расчёте отсутствует. [Проверенные наблюдаемые](https://github.com/IgorSabirov/vm-lab/blob/9f57d11a156bdccf9baeebb288989b3c75938ae1/analysis/ADD_BH1_CCC_PENROSE_20261119/REPORT.md) |
| Нейтрино и ГВ | Тензорное возмущение удовлетворяет $h''+2\mathcal H h'+k^2h=16\pi G a^2\pi^{TT}$ в конформном времени. | В отчёте заданы контракт и интегральный предел $h_0^2\int\Omega_{\rm GW}d\ln f\lesssim5.6\times10^{-6}\Delta N_{\rm eff}$ при оговорённой радиационной истории. Источник $\pi^{TT}$ и лучевая проекция $T_{kk}$ различны. Их совместное развитие и распространение луча в этом отчёте не вычислялись. [Архитектура](https://github.com/IgorSabirov/vm-lab/blob/9f57d11a156bdccf9baeebb288989b3c75938ae1/analysis/NEUTRINO_GW_ARCHITECTURE_20261118/REPORT.md) |
| Сербская кусочно-плоская модель | Сохранённая трасса содержит 46 событий на заданных интервалах. | Проверены сигнатура и неоднозначность ориентации. Эволюция метрики от материального источника в трассе отсутствует. [Результат](https://github.com/IgorSabirov/vm-lab/blob/9f57d11a156bdccf9baeebb288989b3c75938ae1/analysis/SERBIAN_TIME_BRIDGE_20261108/RESULT.md) |

**Граница поиска.** В полном списке из 17 702 записей дерева указанной ревизии vm-lab не найден путь с именем QMM. В 143 записях непосредственно под `analysis/` отсутствуют отдельные каталоги с именами QMM, IsingCauset, CDT и LQG. Для IsingCauset есть внешний контракт в состоянии `DRAFT` с `execution_enabled=false`. Перечень имён путей ограничивает этот вывод. В QMM значения 15.7, 16.1 и 16.4 млрд лет происходят из таблицы 2 авторов. В их статье длительности вычислены с их модифицированным фоном и подобранными параметрами. В корпусе они используются как опубликованные числа. Счёт циклов по приросту imprint-энтропии и размерный интеграл через $H$ — разные операции. [Контракт IsingCauset](https://github.com/IgorSabirov/vm-lab/blob/9f57d11a156bdccf9baeebb288989b3c75938ae1/infra/external/contracts/ISINGCAUSET.json) · [Таблица авторов QMM](https://www.mdpi.com/1099-4300/27/10/1043) · [Использование в ToV](EVENT_CLOCK.md).

В продолжении проверены опубликованный $QD$, два соглашения о границе $I_3$ и самостоятельный обратимый кандидат выбора контактов. На другом входе заново интегрированы восемь содержаний с обратным ходом энергии связи в фон на окне 185.6–1715.9 с. Модель учитывает фотонное тепловыделение на заданной опорной истории. Шкалы $h,V,\Gamma_0$ и связь этого входа с ADD открыты. [Портовая динамика](ADD_PORT_ENERGY.md) · [обратная связь обилий](BBN_BINDING_FEEDBACK.md).

В проверке перехода от портов к лучу внешнее двухпоточное вложение даёт конкретный $T_{kk}$ радиационной компоненты. На одной истории внешние поперечные приливные поля дают разные формы и разные отношения интервалов. Для BBN вариационное уравнение разрешает абсолютные изменения обилий на исходном окне. При передаче всего тепла фотонам отклик дейтерия положителен, при передаче в пробную свободную компоненту его первая производная отрицательна. [Условия оптического вложения](ADD_PORT_ENERGY.md#что-из-порта-получает-один-луч-при-заданном-вложении) · [чувствительность теплового канала](BBN_BINDING_FEEDBACK.md#зависимость-от-получателя-тепла).

## Доноры порядка, источника и оптики

Уравнение Hellen и соавторов позволяет проверить R151 по трём локальным напряжениям. Эйнштейн–Власов даёт эволюцию уже заданного распределения и поля. У Glaser проверяется совместная мера спинов и причинных порядков, у Patrick измеряется изменение гидродинамического фона. Для контакта $(5,5)$ у этих источников остаются открытыми закон столкновения и отображение выходов на генератор. Несколько тиков одного зонда также не образуют открытой области световых наблюдений в задаче Kurylev–Lassas–Uhlmann. [Сопоставление всех доноров по обязательствам Q10, границы и первоисточники](R151_CLOCK_AND_Q10_DONORS.md)


<a id="qcd-de"></a>

## QCD-DE · внешний фон и незакрытый мост

Каталог [qcd_de/README.md](qcd_de/README.md) принимает два программных донора и фиксирует постановку моста. Паспорт Q10 и статусы вопросов не меняются. `metric_b` остаётся EXTERNAL: для изменения b по-прежнему нужен отдельный закон, и этот каталог закон не даёт.

Четыре раздела, которые нельзя читать как один результат:

| Раздел | Где | Что действительно передаётся |
|---|---|---|
| Внешние доноры | [qcd_de/DONORS.md](qcd_de/DONORS.md) | Фон `class_qcd` на пине `c572138a665530bf0f8d8871f66a51354f3303ce`: \(H\), \(\beta\), \(\rho_q\), эффективное \(p_q\). Лицензия форка не подтверждена. CosmoCAT на пине `c23d7902b554d8318cd78b125e2d8c30c9f8c493`, лицензия MIT: постобработка цепей. Не передаются возмущения, кривизна, цепочки, числа статьи и микрофизика \(\beta\). |
| Карта интерфейсов | [qcd_de/INTERFACES.md](qcd_de/INTERFACES.md) | Требования к мере, индексу, спектру, голономиям и будущему переносу источника. Интерфейс не установлен. |
| Заявки, не результаты | [qcd_de/BRIDGE.md](qcd_de/BRIDGE.md), [qcd_de/BOUNDARY_RESPONSE.md](qcd_de/BOUNDARY_RESPONSE.md) | Уровни A–H, реестр BR-01…BR-22, ТЗ граничного опыта со статусом UNRESOLVED. |
| Блокеры и происхождение | [qcd_de/GATES.md](qcd_de/GATES.md), [qcd_de/SOL_SESSION.md](qcd_de/SOL_SESSION.md) | Шлюзы 0–7. Сессионный каркас Sol — не прогон `results/` и не закрытие `metric_b`. |

Пробел `explanatory.ini` форка CLASS записан в карточке донора. Журнал [donor_readmes/README_GAPS_FOLLOWUP_20261201.md](donor_readmes/README_GAPS_FOLLOWUP_20261201.md) этим не пополняется.
