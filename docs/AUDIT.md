# Репозиторий: аудит и карта этапов

## Исходное состояние

- Git clean, ветка `main`; история: `bcfc2c1` добавил notebook, `d09168d` существенно расширил его. В репозитории был один tracked-файл `md_simulation.ipynb`, без Python-пакета, схем, тестов, lock-файла или README.
- Notebook из 30 ячеек — Colab-ориентированный сценарий YTHDF2–irinotecan. Ячейки напрямую используют `runs/YTHDF2_irinotecan`, фиксированные имена, абсолютные/встроенные пути через рабочую папку и глобальные переменные.
- Встроенные результаты показывают привязку части анализа к 315571 атомам, 8623 атомам белка, 81 атому лиганда, 2000 кадрам; это условия конкретного примера, не общие требования системы. Некоторые операции дублируют проверки и обработчики subprocess.
- Сохранён исходный notebook вместе с историей. Новый notebook — интерфейс к Python API.

## Карта существующих этапов и контрактов

| Стадия | Вход | Выход | Программы / замечания |
|---|---|---|---|
| Фиксация настроек и входов | protein PDB, ligand SDF, globals | JSON конфиг, локальные копии | Исходный сценарий копировал вход только если целевой файл отсутствовал: checksum не контролировался |
| Параметризация малого лиганда | SDF, формальный net charge, residue name | GAFF2 MOL2, frcmod, LEaP library | `antechamber -c bcc`, `parmchk2`, `tleap`; заряд задавался пользователем |
| Белок | PDB | pdb4amber PDB | `pdb4amber`; PDBFixer в существующем workflow не применялся |
| Комплекс и металлы | protein/ligand coordinates, metal flags | combined/normalized PDB | кастомная логика PDB; metals сохраняются, но их bonded/nonbonded force-field treatment требует отдельной валидации |
| Растворитель и топология | prepared complex, force field, water/ion options | prmtop, crd, PDB | `tleap`, TIP3P, neutralization, optional ions |
| Минимизация и equilibration | AMBER topology/coordinates | OpenMM checkpoint/state/log/trajectory | OpenMM; исходный notebook удалял старые checkpoint, что исключало надёжное продолжение; содержит minimization и NPT barostat для solvent systems |
| Production | topology, equilibration state | DCD, checkpoint, XML, final PDB | OpenMM; в notebook есть part DCD при resume и частичные проверки, но XML fallback и сегменты не имеют строгого manifest |
| MD analysis | prmtop, DCD | RMSD/RMSF/COM, metal checks, solute trajectory, figures | MDTraj, CPPTRAJ, ParmEd, NumPy/Pandas/Matplotlib; большие hardcoded expected counts |
| MM/GBSA | topologies, sampled trajectory | MMPBSA output/summary | `cpptraj`, `MMPBSA.py`, `sander`; sampling и input checks специализированы |
| Docking consensus | внешние TSV/consensus maps | таблицы и figures | отдельная необязательная ветка, не подготовка/симуляция MD |

## Сценарии, выявленные в notebook

Белок плюс малый лиганд (GAFF2/AM1-BCC), TIP3P solvated AMBER systems, металлы, модифицированные нуклеиновые кислоты, анализ RMSD/RMSF/COM, металл-белковых контактов, MM/GBSA и docking-consensus tables. Общая поддержка всех типов металлов/модифицированных оснований не доказана: исходник содержит пользовательские преобразования и контрольные числа для одного комплекса. Новый builder ограничивает автоматический путь standard protein PDB + optional small ligand и явно отказывает при metal element; модифицированные residues требуют специалистской настройки LEaP и независимой проверки параметров.

## Решения миграции

- Копирование входов внутрь `inputs/`; в JSON хранятся SHA256 и размер. Изменённый файл приводит к ошибке проверки.
- Стадии AmberTools build кэшируются отдельно от запусков; кэш зависит от checksums, настроек force field/solvation, версии команд и версии builder. OpenMM trajectories не кэшируются.
- Checkpoint OpenMM сохраняется вместе с checksum и fingerprint topology/coordinates/settings/OpenMM/platform/properties; DCD сегменты — отдельные, не дописываются к старой траектории.
- Для точного resume требуется совместимая OpenMM platform/device/build; checkpoint OpenMM не является переносимым форматом. Не используется XML fallback под видом точного восстановления.
- JSON Schema плюс семантическая проверка файлов и контрольных сумм — до создания запуска.
- Исходные физические параметры сохранены: ff14SB/GAFF2 AM1-BCC, TIP3P, 310.15 K, 1 bar, 2 fs, 1 ps⁻¹ friction, 1,000,000 equilibration steps и 5,000,000 production steps. Вывод equilibration 100 ps/checkpoint 100 ps/log 10 ps; production trajectory/log 5 ps/checkpoint 50 ps. Padding 8 Å. Новые значения seed=2026 и шаг минимизации 1000 iterations заданы явно.

## Внешние проекты

Проверка репозиториев и опубликованных метаданных проведена 2026-12-06. AmberTools из [Amber-MD](https://github.com/Amber-MD) устанавливается бинарными пакетами [conda-forge](https://anaconda.org/conda-forge/ambertools) и закрывает ключевые Amber-специфичные стадии. OpenMM — основной поддерживаемый simulation engine с CPU/CUDA/OpenCL; лицензия смешанная по компонентам (большая часть MIT/LGPL, см. upstream notice). PDBFixer (MIT) доступен для ремонта, но автоматическое добавление пропущенных остатков/атомов влияет на модель, поэтому не включено молча. ParmEd (LGPL; установленная conda-сборка 4.3.1) полезен для проверки AMBER topology/coordinates. MDTraj 1.11.x (LGPL-2.1-or-later) подходит для DCD/AMBER trajectory чтения и анализа.

CPPTRAJ и MMPBSA.py идут в AmberTools и остаются нужными для Amber-специфичных задач. ipywidgets/Jupyter поддерживают локальный интерфейс. Snakemake (MIT; активный общий workflow engine) технически подходит, но добавил бы отдельный DAG runtime к простым локальным стадиям. OpenMM-Setup (MIT; отдельный интерактивный setup app) не обеспечивает manifest/cache/resume требования данного проекта. OpenMMForceFields (MIT) и Espaloma (MIT) — альтернативные источники/подходы к параметризации, но их добавление поменяло бы исходную GAFF2 модель, поэтому они не включены. OpenFF Toolkit (MIT) активно поддерживается, но не нужен для AmberTools/GAFF2 основного сценария.

Источники: [OpenMM repository and component licensing](https://github.com/openmm/openmm), [PDBFixer license](https://github.com/openmm/pdbfixer/blob/master/setup.py), [ParmEd](https://github.com/ParmEd/ParmEd), [MDTraj LGPL-2.1](https://github.com/mdtraj/mdtraj/blob/main/LICENSE), [OpenMM-Setup MIT](https://github.com/openmm/openmm-setup/blob/master/LICENSE), [Snakemake MIT](https://github.com/snakemake/snakemake/blob/main/LICENSE.md), [OpenFF Toolkit](https://github.com/openforcefield/openff-toolkit), [OpenMMForceFields MIT](https://github.com/openmm/openmmforcefields/blob/main/LICENSE), [Espaloma MIT](https://github.com/choderalab/espaloma/blob/main/LICENSE), [CPPTRAJ](https://github.com/Amber-MD/cpptraj).
