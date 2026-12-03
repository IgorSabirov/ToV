# SRC-BT — карта исходных строк

## Паспорт

- Первичный источник: [`source.txt`](source.txt)
- Донор: [`IgorSabirov/vm-lab`](https://github.com/IgorSabirov/vm-lab), commit `028f6018a2f8dab0518fad3e54133fc14aebc16d`, path `analysis/BT_20261203/БТ.txt`
- PR фиксации байтов: [#238](https://github.com/IgorSabirov/vm-lab/pull/238)
- Размер: 348 461 байт; SHA-256: `1494497dcc93c1dcb051f6bea29f3bbd676326647c6576ced2347a429d19abcd`
- 4 424 логические строки по Python `str.splitlines()`; 609 U+2028 сохранены. `bytes.splitlines()` даёт 3815 и не является нумерацией.
- Приём: `SOURCE_ONLY`; состояние распределения: `PARTIAL`.

## Распределение

| Строки | Назначение |
|---|---|
| 1–4424 | Не распределено. Цели пусты. Записи CLM, H, OP, EXP и RUN из этого поступления не создаются. |

Полный `source.txt` — единственная дословная выдержка `[1,4424]`. Эта карта не заменяет исходник и не повышает статус ни одной конструкции BT.
