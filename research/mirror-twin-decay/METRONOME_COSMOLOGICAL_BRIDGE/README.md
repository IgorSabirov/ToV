# METRONOME_COSMOLOGICAL_BRIDGE

Самостоятельный расчёт по проекции зеркального сектора, M1 и R130. Подробное описание и определения находятся в REPORT.md. Модель переносит энергию в зеркальный сектор. Каждая таблица и график относится к численной модели.

## Воспроизведение

Для проверки сохранённых таблиц достаточно выполнить `python3 verify.py` из распакованного каталога. Для пересчёта с нуля выполните `bash reproduce.sh`. Нужны Bash, Git, GCC/G++ с OpenMP, make, gzip и доступ к репозиторию srbPhy/class_twin. Обе сборки CLASS выполняются в отдельной временной копии. Основной запуск сделан с Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3 и Matplotlib 3.10.8. График строится командой `python3 figure.py`. SHA256SUMS относится к поставленным файлам; текст журналов и результаты вычислений с плавающей точкой могут зависеть от среды.

| Файл | Содержимое |
|---|---|
| inputs/r01.ini, r05.ini, r10.ini | Нативные контрольные входы vm-lab e49471ae3bb455ccbf8ed36044575a8a73986b20, каталог analysis/MIRROR_TWIN_HIGGS_20261207/projection/inputs |
| inputs/r130_base.cpp | Ориентированное FCC-кольцо, переход и подсчёт предшественников. Донор vm-lab 6ba585f7592ade71291fa4de85b9facf9d718bac, analysis/METRONOME_TWO_CHANNEL_20261210/followup_gates/src |
| class_split.patch | Необязательный вход для доли фотонов в class_twin f9e9ffd698af97e112b4c2c5d40a08cccffdd4a3 |
| transfer.py, sensitivity.py | Распад, задержка и обмен между двумя компонентами радиации; вариации ветвления, дозы и оптической глубины |
| histories.cpp, history_scores.py | Полный перебор, префиксы историй, прогноз отказа на отложенных начальных словах |
| diagnostics.py | Проверки квадратичной ширины, двух часов и неединственности спектра при равной энергии |
| results/partition.csv, transfer.csv.gz, dual_integrals.csv, sensitivity.csv | Конечные доли, временны́е потоки, два интеграла и чувствительность к допущениям. Пути в строках таблицы отсчитываются от results/ |
| results/class_effects.csv, class_spectra.csv.gz, class_background.csv | Линейная мощность при z=0, значения на k-сетках CLASS и фон на девяти красных смещениях. k в h/Мпк, P в (Мпк/h)³ |
| results/class_inputs_logs/ | Конфигурация и журнал всех 44 запусков, включая 15 уточнённых и два контроля YHe |
| results/history_counts.csv.gz, predictors.csv, fold_scores.csv, census.csv, risk_windows.csv | Полные счётчики наблюдаемых историй по такту и блоку, оценка прогнозов, неоднозначные истории и оба окна риска |
| results/cyclic/ | Аналогичные таблицы для удержания всех циклических перестановок стартового слова в одном блоке |
| results/thermal_templates.csv, spectral_witness.csv, controls.json, leak.csv | Тепловые спектры, контрпример и диагностические численные результаты |
| results/verification.json | Сводка независимых контролей опубликованных таблиц |

Физический протокол «фазы тройки → символ R130» зафиксирован отдельно в phase_symbol_v1 ветви vm-lab #265. Для этих расчётов видеоданные не использовались. Базовые контрольные PR — [vm-lab #265](https://github.com/IgorSabirov/vm-lab/pull/265), [ToV #125](https://github.com/IgorSabirov/ToV/pull/125) и [ToV #126](https://github.com/IgorSabirov/ToV/pull/126).
