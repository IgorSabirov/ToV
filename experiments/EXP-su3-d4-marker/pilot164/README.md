# Воспроизведение входов #164

Код этой версии генерирует четыре калибровочные цепи. Имена файлов, параметры генератора случайных чисел, хеши первичных исходников и SHA-256 двоичного ядра сохранены в [регистрации](registration.json). Результаты на 4 096 циклах приведены в [отчёте](SU3-164-calibration-4096.md). SHA-256 сохранённой поставки `SU3-164-calibration-4096.zip` — `d6844d62092a272a5fd21c7888e6cc6df25a1ce0e0a190c2e9b2923f3b96d208`.

Для запуска из этого каталога нужен Linux x86-64 с AVX2, GCC 14.2, Python 3.12 и NumPy 2.3.5. Научные модули и контрольные исходники из vm-lab доступны в закреплённом коммите. Для расположения, записанного в регистрации, извлеките подкаталоги full_run/software и run_design рядом с pilot164. Выполните команды в отдельной рабочей копии. VM_LAB обозначает локальный клон vm-lab.

```bash
mkdir -p ../verify_pr24
git -C "$VM_LAB" archive c3bc771d1daa292d5d9fd3e1d17bf4d3d6d01c92:analysis/R135_PHYSICAL_SECTOR_X_20261120 full_run/software run_design | tar -x -C ../verify_pr24
g++ -std=c++17 -O3 -mavx2 -ffp-contract=off -fcx-limited-range -fPIC -shared kernel.cpp -o kernel.so
sha256sum kernel.so
```

Оригинальный исполнитель проверяет хеши источников и скомпилированного ядра перед запуском. Требуемая среда и точный хеш сборки приведены в регистрации. В сохранённой поставке находится исходный двоичный файл. Для другой платформы нужна отдельная проверка воспроизведения полей.

```bash
for seed in 13501 13502 13503 13504; do python driver.py "$seed" --target 2048; done
python extend_small.py
```

Продление использует исходные потоки и условие из [регистрации продления](extension_registration.json). После генерации каталог run пригоден для [считывателей #165](../marker165/REPRODUCE.md). Версия первичных источников закреплена хешами файлов. [Донор r135](https://github.com/IgorSabirov/vm-lab/tree/c3bc771d1daa292d5d9fd3e1d17bf4d3d6d01c92/analysis/R135_PHYSICAL_SECTOR_X_20261120).
