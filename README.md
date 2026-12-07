# Local MD Pipeline

Локальный workflow для Linux/WSL2: **AmberTools** строит AMBER topology, **OpenMM** выполняет MD. CLI и основной notebook [md_simulation.ipynb](md_simulation.ipynb) вызывают один Python API. Проект распространяется по [лицензии MIT](LICENSE). Исходная 30-ячеечная версия сохранена как справочный материал: [notebooks/md_simulation_legacy.ipynb](notebooks/md_simulation_legacy.ipynb). Аудит и карта унаследованных этапов: [docs/AUDIT.md](docs/AUDIT.md).

## Установка на Linux/WSL2

В WSL2 откройте Ubuntu-терминал и храните репозиторий в Linux filesystem, например `~/src/Local-MD-simulation-pipeline`. Для установки пакетов нужен `micromamba` (или установленный `mamba`). Если `micromamba` ещё нет, установите его по [официальной инструкции](https://mamba.readthedocs.io/en/stable/installation/micromamba-installation.html); после установки перезапустите терминал.

```bash
cd /path/to/Local-MD-simulation-pipeline
micromamba create -f environment.yml
micromamba activate local-md-pipeline
python -m ipykernel install --user --name local-md-pipeline --display-name "Python (local-md-pipeline)"
```

Окружение создаётся этой командой; при скачивании Git-репозитория Python и научные пакеты сами не устанавливаются. Если имя `local-md-pipeline` уже занято, задайте новое:

```bash
micromamba create -f environment.yml -n local-md-pipeline-wsl
micromamba activate local-md-pipeline-wsl
python -m ipykernel install --user --name local-md-pipeline-wsl --display-name "Python (local-md-pipeline-wsl)"
```

`environment.yml` использует бинарные пакеты conda-forge. Для точного Linux x86_64 повторения используйте зафиксированные URL и MD5 из explicit lock:

```bash
micromamba create -n local-md-pipeline --file locks/linux-64.explicit.txt
micromamba activate local-md-pipeline
python -m pip install -e .
```

`environment.yml` — читаемый источник зависимостей; explicit lock следует обновлять намеренно после пересборки и smoke-check нового окружения. Lock привязан к Linux x86_64, lock-файл содержит 329 conda-forge artifacts.

После создания окружения Python и библиотеки готовы к запуску notebook. Регистрация через `ipykernel install` даёт ядру понятное имя в Jupyter и VS Code.

## Диагностика

```bash
micromamba activate local-md-pipeline
mdpipe doctor
python -m pip show local-md-pipeline
```

`doctor` перечисляет Python-пакеты, AmberTools executables и OpenMM platforms. Для GPU нужна совместимая система CUDA/драйвер; начните с CPU, если CUDA не отображается.

В WSL видеокарту предоставляет драйвер NVIDIA, установленный в Windows. Не ставьте Linux-драйвер NVIDIA внутрь WSL. В `environment.yml` runtime CUDA закреплён на 13.4, чтобы согласовать его с проверенным драйвером WSL; отдельная установка CUDA Toolkit в WSL не нужна. Проверяйте доступность командой `nvidia-smi`, затем `mdpipe doctor`. Если карта доступна, в протоколе выберите платформу `CUDA`; `CPU` остаётся значением по умолчанию для переносимости.

Проверено в этом окружении: WSL2, GeForce RTX 3060 Laptop GPU, NVIDIA UMD 13.4, OpenMM 8.6.1 с CUDA runtime 13.4. `mdpipe doctor` создал CUDA context, а короткий smoke расчёт прошёл build → simulation/resume → analysis на GPU.

## Создать проект и настроить систему

Входы копируются внутрь проекта в `inputs/`; `system.json` хранит SHA256/размер исходных копий. Изменение входа после регистрации блокирует проверку до явного обновления системы.

```bash
mdpipe init ~/md-project --name demo
# Белок и необязательный малый лиганд регистрируются одной командой:
mdpipe add-system ~/md-project complex --protein /path/to/protein.pdb \
  --ligand /path/to/ligand.sdf --ligand-resname LIG --ligand-charge 0
```

`add-system` создаёт новую систему. Настройки находятся в `protocols/default.json`; для сохранения отредактированного JSON примените `mdpipe protocol-save ~/md-project /path/to/protocol.json`. Команда валидирует схему до записи. Список и описание систем доступны через `mdpipe systems` и `mdpipe system ~/md-project complex`.

## Notebook

### Выбор ядра в VS Code

Откройте папку проекта в WSL-окне VS Code, затем `md_simulation.ipynb`. В правом верхнем углу нажмите **Select Kernel → Jupyter Kernels → Python (local-md-pipeline)**. Если создали окружение с другим именем, выберите соответствующий kernel. При отсутствии пункта проверьте, что установка завершилась, и повторите `ipykernel install` из шага установки. VS Code запоминает выбранное ядро для notebook. [Инструкция VS Code по выбору ядра](https://code.visualstudio.com/docs/datascience/jupyter-kernel-management).

```bash
cd /path/to/Local-MD-simulation-pipeline
micromamba activate local-md-pipeline
jupyter lab md_simulation.ipynb
```

Выполняйте ячейки сверху вниз. В панели notebook:

1. Создайте проект или откройте существующий каталог с `project.json`.
2. Укажите PDB белка и, при необходимости, SDF/MOL2 малого лиганда; задайте residue name и net charge.
3. Загрузите протокол, задайте параметры в формах, перенесите их в JSON preview, проверьте и сохраните. Если `mdpipe doctor` показывает CUDA как доступную, выберите `CUDA` в поле «Платформа»; по умолчанию используется CPU.
4. Проверьте проект, выберите ID запуска и создайте отдельный run.
5. Соберите AMBER topology, затем запускайте MD короткими порциями; кнопка остановки просит OpenMM записать поддерживаемый checkpoint.
6. Обновляйте статус и хвост логов; после продолжения или завершения запустите анализ. Таблица, график RMSD и `analysis/report.json` относятся к выбранному run.

Долгие сборка и MD идут в фоновом потоке, поэтому kernel остаётся отзывчивым. После перезапуска kernel заново выберите каталог существующего запуска. При изменении протокола для продолжения существующего run не редактируйте его resolved config: создайте новый run. На этой стадии notebook предлагает backbone RMSD; RMSF/COM, металл-координация, MM/GBSA и docking-consensus из старого сценария пока не подключены к общему API.

## Короткий запуск

Для полной подготовки требуются AmberTools (`pdb4amber`, `antechamber`, `parmchk2`, `tleap`) и подходящие входные структуры. Не используйте этот smoke пример как научную валидацию.

Проверка из checkout использует встроенную маленькую alanine структуру и короткий CPU-протокол:

```bash
REPO=/path/to/Local-MD-simulation-pipeline
mdpipe init ~/mdpipe-smoke
mdpipe add-system ~/mdpipe-smoke ala --protein "$REPO/examples/alanine.pdb"
mdpipe protocol-save ~/mdpipe-smoke "$REPO/examples/smoke_protocol.json"
mdpipe validate ~/mdpipe-smoke --system ala
mdpipe run ~/mdpipe-smoke ala
# Сборка и запуски по напечатанному каталогу:
mdpipe build ~/mdpipe-smoke/runs/ala/<run-id>
mdpipe simulate ~/mdpipe-smoke/runs/ala/<run-id> --steps 2
mdpipe resume ~/mdpipe-smoke/runs/ala/<run-id> --steps 4
mdpipe analyze ~/mdpipe-smoke/runs/ala/<run-id>
```

`examples/alanine.pdb` — техническая fixture для проверки software path, а не научно подготовленная биологическая модель.

Default-протокол сохраняет исходные длительности: 1,000,000 equilibration steps (2 ns) и 5,000,000 production steps (10 ns) при 2 fs; он не является коротким smoke test.

```bash
mdpipe validate ~/md-project --system complex
mdpipe run ~/md-project complex
# Скопируйте напечатанный каталог запуска:
mdpipe build ~/md-project/runs/complex/<run-id>
# Запускайте отдельные ограниченные порции; повторный вызов продолжает тот же run:
mdpipe simulate ~/md-project/runs/complex/<run-id>
mdpipe resume ~/md-project/runs/complex/<run-id>
mdpipe status ~/md-project/runs/complex/<run-id>
mdpipe analyze ~/md-project/runs/complex/<run-id>
```

Повторите `simulate` для продолжения сохранённого run небольшими порциями. `Ctrl-C` запрашивает корректную остановку; после неё запустите `mdpipe resume RUN`. Notebook имеет кнопку остановки, которая просит сохранить checkpoint. Отдельный расчёт создаётся командой `mdpipe run` и получает уникальный каталог.

## Файлы и кэш

```text
project.json, inputs/, systems/, protocols/
runs/<system>/<run>/run.json, config.resolved.json
  logs/ build/ checkpoints/ trajectory/ analysis/
.mdpipe/cache/<fingerprint>/
```

Каждый run изолирован. Только AmberTools preparation/build допускается к fingerprint-кэшу; OpenMM trajectories всегда принадлежат конкретному запуску. Ключ включает checksums входов, настройки подготовки, обнаруженные версии AmberTools и версию builder. Кэш публикуется атомарным переименованием, защищён exclusive-create lock, выходы проверяются по SHA256. Повреждённая запись перестраивается. При оставшемся lock-файле сначала проверьте, что процесс-владелец завершился, затем удалите именно этот lock вручную. Очистка кэша не трогает inputs/runs:

```bash
mdpipe cache-clear ~/md-project
```

`mdpipe build` показывает `cache_hit` или `cache: miss` с причиной пересчёта.

## Checkpoint и resume

OpenMM checkpoint проверяется по checksum и fingerprint topology/coordinates, параметров, OpenMM version, platform и выбранных device properties. Несовместимость останавливает запуск. Каждый вызов пишет отдельный DCD segment; при анализе проверяются checksums, число кадров и возрастающий порядок шагов. Checkpoint OpenMM зависит от совместимости платформы, устройства, драйверов и версий; переносимость между устройствами не обещается. Перезапуск с XML state не используется как точное восстановление velocities/RNG. Это соответствует ограничениям из [официального руководства OpenMM](https://docs.openmm.org/latest/userguide/application/02_running_sims.html).

## Ограничения текущей реализации

- Builder автоматизирует стандартный белковый PDB и необязательный малый лиганд GAFF2/AM1-BCC; нужны валидные химические структуры и правильный ligand net charge.
- Сохранённые в notebook metal, модифицированные нуклеотиды, MM/GBSA, детальный RMSF/COM, docking consensus требуют отдельных научно проверенных этапов и пока не подключены к новому CLI. Не считайте их автоматически поддержанными только из-за наличия в старом notebook.
- Металлическое связывание, protonation/tautomer choices, missing loops, disulfides, alternate locations и parameter coverage требуют ручной проверки. Builder не является валидатором научной модели.
- Короткие вычисления проверяют технический путь; не устанавливают достоверность force field или достаточность sampling.
- При аварийном завершении между сохранениями checkpoint последний отрезок работы может быть потерян. DCD frame checkpoints проверяются по границам reporter; научная воспроизводимость RNG после resume ограничена гарантией OpenMM checkpoint для конкретного backend.

## Устранение ошибок

- `... not found`: активируйте `local-md-pipeline`, затем проверьте `mdpipe doctor`.
- `Input checksum changed`: входная копия была изменена после регистрации; проверьте происхождение файла и добавьте структуру с новым `system_id`.
- `Checkpoint is incompatible`: не меняйте платформу, устройство, версии пакетов или resolved protocol; для изменённых условий создайте новый run.
- `tleap` предупреждает о неизвестных параметрах/остатках: остановитесь и разрешите химическую/force-field проблему, не игнорируйте предупреждение.
- CUDA недоступна: сначала проверьте `nvidia-smi` в WSL, затем `mdpipe doctor`. Если `nvidia-smi` не видит GPU, проверьте Windows-драйвер и WSL passthrough. При `UNSUPPORTED_PTX_VERSION` пересоздайте окружение по актуальному `environment.yml`, где runtime закреплён на 13.4. Не устанавливайте Linux-драйвер NVIDIA внутрь WSL.
