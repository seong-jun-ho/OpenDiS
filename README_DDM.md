# OpenDiS DDM (2026-12-09)

OpenDiS(pydis) 전위 동역학에 ABAQUS/Explicit FE(VUMAT)를 결합한 연구실 DDM 코드입니다.
**이 버전부터 심규장 선배의 개선(Cai 분포, 3차원 끝 거리, 응력 보간, r_s = 6a)이 들어간 것이 우리 코드의 기본입니다.**
원래 방식은 비교할 때만 옵션으로 켭니다. 해석해가 있는 검증 케이스 ①–⑤ 로 두 방식을 비교했습니다.

- 결과 슬라이드: https://claude.ai/artifact/24Lfc7QeVp8mE4KG5anck9
- 작업 기록 전체: `docs_port/COWORK_shim_improvements.md`
- 이 폴더는 검증 런을 돌린 서버(TGM) 작업 트리를 묶은 것입니다. 기준 커밋은 `docs_port/BASE_COMMIT`(43e06c7, 브랜치 `ddm-upstream-merge`)입니다.

---

## 0. 처음이면: `examples_ddm/`

| 예제 | 무엇 |
|---|---|
| `01_uniaxial_tension_frank_read` | Frank-Read 소스, 단축 인장. 전위가 이동도로 스스로 움직임. 응력–변형률, 전위 밀도 |
| `02_simple_shear_frank_read` | 같은 소스, 단순 전단 |
| `03_nucleation_tension` | 핵생성 켬. 고정된 전위 하나만 넣고 빠르게 당겨 표면에서 루프가 생기는지 확인 (원래 방식이 기본) |

각 폴더에서 `sbatch run.sh <태그>` 한 줄이면 돌고, 끝나면 그림·csv 가 나옵니다. 자세한 건 `examples_ddm/README.md`.
해석해와 맞추는 검증(전위 쌍의 힘, 파일업 등)은 예제와 겹치지 않게 `tests/verify1_…`–`verify5_…` 에만 있습니다(6절, 부록).

---

## 1. 코드 구조

```
core/pydis/                    원래 OpenDiS(pydis): 전위 동역학 엔진 (네트워크, 힘, 이동도, 시간 적분, 충돌, 재메쉬)
extensions/eig_fem/eig_fem_dis/   연구실 DDM 확장: pydis <-> ABAQUS 결합
  simulate/sim_eig_fem_dis.py     결합 시뮬레이션 루프 (pydis 의 SimulateNetwork 를 상속)
  calforce_ddm.py, calforce/      FE 응력 x b + r_s 안 이웃에 대한 DD 보정으로 힘 계산
  prod_protocol.py                ABAQUS 와 파일로 주고받기 (Dis_Segs, Output_stress, 플래그)
  stress_interp.py                요소 중심 선형 보간 (이번에 추가)
  mobility/, surface_topology/    표면 근처 이동·위상 처리
  abaqus/VUMAT_*.for              ABAQUS 쪽: 전위가 쓸고 간 면적 -> 요소 소성변형률(eigenstrain)
tests/verify1_edge_dislocation_in_cylinder   ① 원통 축의 칼날 전위 1 개: FE 전단 응력 vs 해석해
tests/verify2_opposite_dislocation_pair      ② 반대 부호 전위 쌍: 거리마다 서로 당기는 힘 vs 해석해
tests/verify3_pileup_8_dislocations          ③ 파일업 8 개: 기준 평형 위치에서 남는 힘 (0 이어야)
tests/verify4_prismatic_loop_in_cylinder     ④ 원통과 같은 축의 프리즘 루프: 축 방향 응력 vs 해석해
tests/verify5_stroh_pileup_100               ⑤ 파일업 100 개: 머리 앞 응력과 남는 힘 vs Stroh 식
tests/shim_common/                           후처리, 규장 선배 기준 스크립트
examples_ddm/                     처음 돌려 보는 예제 3개 (인장, 전단, 핵생성)
```

매 스텝의 고리는 이렇습니다.
1. pydis 가 전위를 움직이고 세그먼트의 이전·현재 위치를 씁니다.
2. ABAQUS 가 한 창만큼 돌며, VUMAT 이 그 이동의 슬립을 요소 소성변형률로 넣고 응력을 풉니다.
3. 요소 응력을 읽어 세그먼트 위치의 FE 응력을 만듭니다.
4. 힘 = FE 응력 × b + DD 보정 → 1로.

이번 개선은 **2번의 "슬립을 요소에 나눠 주는 방식"** 과 **3번의 "응력을 읽는 방식"** 을 바꾸고, 4번의 보정 거리를 거기에 맞춘 것입니다.

---

## 2. 기본 설정 (개선판)과 원래 방식

| | 개선판 (기본) | 원래 방식 (비교용) |
|---|---|---|
| 슬립을 요소에 나눠 주는 방식 | Cai 분포 w(r), 4a 에서 자름 + 세그먼트 끝 3차원 거리 (`_w3d` VUMAT) | 반경 `EffSlip` 안 요소에 같은 양, 끝면 밖은 버림 (원래 VUMAT) |
| 응력 읽기 | 요소 중심 사이 선형 보간 (Delaunay 사면체, 1층 판은 삼각형) | 전위가 들어 있는 요소의 값 |
| DD 보정 거리 r_s | 6a (a = 400 b 이면 2400 b) | 500 b (예제는 200 b) |
| 켜고 끄기 | 아무것도 안 줌 (기본) | 검증 드라이버: `KERNEL_RATIO=0 STRESS_INTERP=0 SEG_TOL=500`, 예제: `IMPROVED=0` |

- 검증 드라이버(`tests/verify1–5`)와 예제 01·02 는 옵션 없이 돌리면 개선판입니다. 이 배포본에서 기본값을 바꿨고, 줄마다 `(12/09 배포본)` 표시가 있습니다.
- 라이브러리 쪽(`ProdProtocol(interp=False)`, 원래 VUMAT 파일)은 그대로 두었습니다. 그래서 예전 드라이버(tests 21–24)는 예전처럼 돕니다. 새 드라이버를 만들 때는 예제 드라이버처럼 개선판을 켜세요.
- a 는 요소 크기 h 의 4배(요소 100 b 에 a = 400 b)로 검증했습니다.

---

## 3. 검증 결과 요약

오차는 모두 해석해 기준입니다.

| 케이스 | 측정 | 원래 방식 | 개선판 | 규장 선배 개선판 (참고) |
|---|---|---|---|---|
| ① 원통 축의 칼날 전위 1개 | 지나가지 않은 쪽 0–500 / 500–1000 / 1000–2000 b | 26.0 / 11.1 / 5.0 % | **2.0 / 0.6 / 0.9 %** | 0.5 / 1.8 / 1.8 % |
| ② 반대 부호 전위 쌍 | d 100–2000 b, 6개 평균 (최대) | 12.3 % (29.9 %) | **0.6 % (1.8 %)** | 1.3 % (2.0 %) |
| ③ 파일업 8개 | 남는 힘 / τ 평균 (최대) | 13.4 % (26.9 %) | **0.4 % (0.6 %)** | 1.7 % (2.3 %) |
| ④ 프리즘 루프 | ρ 600 / 1200 / 1800 b 에서 계산 / 기준 | 0.617 / 0.943 / 1.297 | **1.000 / 1.005 / 1.010** | 1.001 / 1.001 / 1.004 |
| ⑤ Stroh 파일업 100개 | 남는 힘 / τ 평균 (최대) | 16.1 % (81.3 %) | **1.1 % (24.3 %)** | 2.2 % (17.9 %) |

---

## 4. 설치

필요한 것: Linux, Python 3 (검증은 3.10 + numpy 1.22 + scipy 1.8), gcc, ABAQUS/Explicit + Intel Fortran(검증은 ABAQUS 2024), Slurm.

```bash
cd OpenDiS_DDM_20261209
bash build_pydis.sh        # lib/libpydis.so 와 lib/pydis_lib.py 를 만들고 import 를 확인
python3 extensions/eig_fem/eig_fem_dis/stress_interp.py   # 보간 자체 시험 (오차 1e-13 대)
```

ExaDiS(`core/exadis`)는 DDM 에 필요 없어 넣지 않았습니다.

---

## 5. 검증 케이스 다시 돌리기

```bash
bash run_case.sh <1-5> <before|after>     # before = 원래 방식, after = 개선판. Slurm 에 제출 (--local 이면 이 셸에서)
bash post_case.sh <1-5> <before|after>    # 끝난 뒤 3절 표의 숫자
```
`run_case.sh` 는 부록의 명령을 값까지 그대로 부릅니다. 앞에 환경 변수를 붙이면 그 값이 우선합니다.

---

## 6. 꼭 알아야 할 것

1. **첫 ABAQUS 창에서는 슬립이 빠집니다.** 결합의 첫 창에서는 VUMAT 이 세그먼트를 요소에 배치하지 못해(run.log `FEMSTRESS: N segments, 0 written, N not placed`), 그 창에서 한 이동의 슬립이 통째로 빠집니다.
   - `PRE_STEPS=1`: 처음에 움직이지 않는 스텝을 하나 둡니다.
   - `X0_IN=1`: 표면에서 들어올 전위를 원통 밖이 아니라 표면 5 b 안쪽에서 기다리게 합니다.
   - ②④⑤ 는 켰습니다. ④ 는 끄면 첫 이동(반경 1 → 100 b)의 슬립이 빠져 루프 중심 쪽 응력이 처집니다(개선판, r < 700 b 의 rms 오차 7.27 → 0.86 MPa).
   - 이동도로 움직이는 런(예제 01·02)은 첫 스텝 이동이 작아 영향이 작습니다.
2. **선형 이론과 비교할 때는 `nlgeom=NO` + `_nospin` VUMAT 을 쓰세요.** 덱 기본은 `*Step, nlgeom=YES` 이고, VUMAT 은 받은 슬립의 소성 spin 만큼 결정 좌표계를 돌립니다.
   - 한 면에 슬립이 수십 b 넘게 쌓이면(⑤ Stroh, 100 b), 둘 다 선형 이론에 없는 항을 만듭니다. 꼬리 전위 힘이 기준 −160 대신 −385 MPa 로 나왔습니다.
   - ⑤ 최종 런은 `ABQ_DIR=ABAQUS_nl0`(nlgeom=NO 덱)과 `VUMAT_NAME=..._nospin.for` 를 썼습니다.
   - ①–④ 는 슬립이 1–8 b 라 영향이 없습니다. 예제 01–03 은 원래대로 nlgeom=YES, 회전 켬입니다.
   - **실제 DDM 계산에서 이 둘을 어떻게 둘지는 따로 정해야 합니다.**
3. **ABAQUS/Explicit 은 울립니다.** 힘·응력은 마지막 스냅샷 하나가 아니라 정지 구간의 응력 파일을 평균해서 잽니다(`KEEP_STRESS=1` → `_run_*/stress_history/`).
4. **TGM 전용인 부분**
   - `run*.sh` 의 `module add compiler/2023.1.0 mpi/2021.12.1 mkl/2023.1.0 ABAQUS/2024`, `export PATH=/TGM/local/bin:$PATH` 두 줄은 환경에 맞게 바꾸세요.
   - 작업 폴더 경로는 `sbatch` 를 부른 폴더(`$SLURM_SUBMIT_DIR`)입니다. **`sbatch` 는 각 케이스·예제 폴더 안에서 실행하세요**(`run_case.sh` 는 알아서 들어갑니다).
   - TGM Slurm 은 메모리를 따로 안 주면 노드 메모리 전체를 잡습니다. `--mem=16G` 를 붙이세요(예제 `run.sh` 에는 들어 있음).
5. **개선판에서는 핵생성 금지 영역이 4a 로 넓어집니다.** VUMAT 은 전위 세그먼트에서 `EffSlip` 안에 있는 요소를 SDV14 = 1 로 표시하고(움직였는지와 무관), 그 표면 요소에는 응력 대신 1.0 을 써서 핵생성을 막습니다.
   - 이 반경 `EffSlip` 이 원래 방식은 200 b 인데 개선판(`_w3d`)은 컷 4a = 1600 b 입니다.
   - 1000 b 상자에 전위가 하나라도 있으면 표면 요소 전부가 금지돼 핵생성이 0 이 됩니다. 예제 03(핵생성)을 개선판으로 돌렸을 때 SurfaceStress 가 전부 1.0 이었습니다.
   - 그래서 예제 03 은 원래 방식이 기본입니다. **핵생성을 개선판과 함께 쓰려면 이 반경을 a 로 둘지 정해야 합니다**(VUMAT 수정 필요, 아직 안 함).
   - 반대로 핵생성 루프가 FEM 에 까는 소성변형 총량은 개선판이 정확합니다. 루프 하나를 강제로 넣고 odb 에서 εᵖ = LE − C⁻¹:σ 를 부피적분해 b·A_loop 과 비교했습니다(`tests/test26_nuc_fem`).
     - 원래 방식은 요소를 통째로 집어 정수 개로 양자화됩니다. 0.956–1.324 배로, 루프 크기·격자 위치·표면 거리에 따라 달라집니다(R 50 b 에서 1.32 배, 표면 50 b 안쪽에서 1.08 배).
     - 개선판은 세그먼트마다 실제로 집힌 요소의 (가중치 × 부피) 합으로 나눠서, 여덟 경우 모두 1.002 배였습니다.
6. **시간**(1 CPU, ABAQUS cpus=1, 노드가 한가할 때)
   - 검증 ①: 약 2–3 시간(`run_c1.sh` 제한을 4 시간으로 늘림), ②: 1–2 시간, ③: 약 1 시간, ④: 2–3 시간(원래 방식 2.2, 개선판 2.9 시간), ⑤: 런 하나에 4.5–5 시간.
   - 예제: `examples_ddm/README.md` 참고.

---

## 7. 이번에 새로 생기거나 바뀐 파일

- `extensions/eig_fem/eig_fem_dis/stress_interp.py` (새 파일): 요소 중심 선형 보간.
- `extensions/eig_fem/eig_fem_dis/prod_protocol.py`
  - `interp` 옵션.
  - `Output_stress` / `Surface_stress` 의 `****` 칸(지수 −100 이하 언더플로) 읽기: 그 줄만 고정폭으로 다시 읽고, 나머지가 1e-6 MPa 미만이면 0 으로 둡니다. ⑤ 같은 큰 메쉬에서 생깁니다.
- `extensions/eig_fem/eig_fem_dis/abaqus/` (모두 새 파일, 원본 VUMAT 은 그대로)
  - `VUMAT_DDM_multiple_DDcycle_w3d.for`: Cai 분포 + 3차원 끝 거리. `make_w3d_vumat.py` 가 원본에서 똑같이 다시 만들어 냅니다.
  - `..._nospin.for`, `..._w3d_nospin.for`: 결정 회전(소성 spin)을 끈 사본(4줄 차이). `make_nospin_vumat.py` 로 만듭니다.
- `tests/verify1_…` ① – `verify5_…` ⑤: 케이스별 드라이버, 메쉬·덱 생성기, ABAQUS 입력, Slurm 스크립트. TGM 작업 때 이름은 `test27_case1` ①, `test31_pair_axis` ②, `test28_pileup` ③, `test29_loop` ④, `test30_stroh` ⑤ 이고 `docs_port/COWORK_shim_improvements.md` 에는 옛 이름으로 나옵니다.
- `tests/shim_common/`: 후처리와 규장 선배 기준 스크립트·csv(수정 없이 사용). `shim_figs/` 는 규장 선배 그림 스크립트(한글 글꼴 Malgun Gothic 을 씀).
- `examples_ddm/`, `run_case.sh`, `post_case.sh`, `build_pydis.sh` (새 파일).
- 그 밖에 작업 트리에 들어 있던 이전 수정(`core/pydis` Makefile 의 `-fPIC`·`SelfForce`, remesh, `disnet.py`, `sim_eig_fem_dis.py` 의 volnorm 고리 등)도 검증 런이 이 트리로 돌았기 때문에 그대로 넣었습니다. 기준 커밋 대비 차이는 `docs_port/changes_vs_43e06c7.patch`, 새 파일 목록은 `docs_port/new_files.txt` 입니다.

---

## 8. 옵션(환경 변수) 한눈에 (검증 드라이버 기준)

| 변수 | 기본 | 뜻 |
|---|---|---|
| `KERNEL_RATIO` | 4 | >0 이면 `_w3d` VUMAT(Cai 분포, 3차원 끝 거리). 컷 = `EFFSLIP × KERNEL_RATIO`. 0 = 원래 VUMAT |
| `STRESS_INTERP` | 1 | 1 이면 요소 중심 선형 보간, 0 이면 요소 값 |
| `SEG_TOL` | 6 × EFFSLIP | DD 보정 거리 r_s (b) |
| `EFFSLIP` | 400 | Cai 의 a / 원래 방식의 원판 반경 (b) |
| `A_CORE` | 드라이버마다 | DD 힘의 코어 반경 a_C (b). 검증은 0.1 |
| `VUMAT_NAME` | `_w3d` 또는 원본 | 쓸 VUMAT 파일 이름 (`..._nospin.for` 등) |
| `ABQ_DIR` | ABAQUS | 런 스크립트가 덱을 복사해 올 폴더 (`ABAQUS_nl0` = nlgeom=NO 덱) |
| `DDM_KERNEL_PBCZ` | 꺼짐 | `_w3d`: z 주기(판 두께, b)로 이미지를 둠. 얇은 판에서 Cai 분포가 잘리지 않게 |
| `DDM_KERNEL_NIM` | 자동 | `_w3d`: 측당 이미지 수 |
| `DDM_KERNEL_2D` | 0 | `_w3d`: 1층 판에서 무한 직선 가중치 |
| `PRE_STEPS` | 0 | 처음에 움직이지 않는 스텝 수 (6절 1) |
| `X0_IN` | 0 | 파일업 드라이버: 대기 전위를 표면 안쪽에 |
| `STEP_B`, `GAP`, `N_SETTLE`, `POS_FILE` | | 파일업 드라이버: 스텝 크기, 전위 간 시작 간격, 정지 스텝 수, 목표 위치 파일 |
| `STEP_D`, `HOLD_D`, `N_HOLD`, `X0` | 25, 100…2000, 16, 0.5 | ② 축 드라이버의 이동·정지 일정 |
| `KEEP_STRESS`, `KEEP_ONLY` | 0, 전부 | 스텝마다 응력 파일 보관, 보관할 스텝 번호 |
| `LOOP_AVG` | 0 | `loop_force.py`: 반경마다 정지 스냅샷 평균 |

---

## 부록: 검증에 쓴 명령 그대로

각 폴더(`tests/verifyN_*`) 안에서 실행합니다. 런은 `_run_<태그>/` 에 생깁니다. (`run_case.sh` 가 이것을 부릅니다.)

### ① 원통 축의 칼날 전위 — `tests/verify1_edge_dislocation_in_cylinder`
```bash
CHARACTER=edge EFFSLIP=400 R_CYL=4000 L_CYL=600 N_STEP=16 N_SETTLE=16 KERNEL_RATIO=0 KEEP_STRESS=1 sbatch --mem=16G run_c1.sh c1_orig
DDM_KERNEL_PBCZ=600 CHARACTER=edge EFFSLIP=400 R_CYL=4000 L_CYL=600 N_STEP=16 N_SETTLE=16 KERNEL_RATIO=4 KEEP_STRESS=1 sbatch --mem=16G run_c1.sh c1_w3dp
```
후처리: 정지 구간 17–30 평균 → `case1_compare.py` → `case1_bands.py` (`post_case.sh 1 ...`).

### ② 반대 부호 쌍, 축에서 만들어 벌림 — `tests/verify2_opposite_dislocation_pair`
```bash
PRE_STEPS=1 KERNEL_RATIO=0 STRESS_INTERP=0 SEG_TOL=500 EFFSLIP=400 A_CORE=0.1 R_CYL=3900 L_CYL=100 N_NODE=2 KEEP_STRESS=1 sbatch --mem=16G run_axis.sh axis_orig_pre
PRE_STEPS=1 DDM_KERNEL_2D=1 KERNEL_RATIO=4 STRESS_INTERP=1 SEG_TOL=2400 EFFSLIP=400 A_CORE=0.1 R_CYL=3900 L_CYL=100 N_NODE=2 KEEP_STRESS=1 sbatch --mem=16G run_axis.sh axis_w3d_pre
python3 ../shim_common/axis_post.py _run_axis_orig_pre elem   400 500  0.1 ../shim_common/shim_csv/c2d_h100_a400_const_e400_t500.csv c2_orig.csv
python3 ../shim_common/axis_post.py _run_axis_w3d_pre  interp 400 2400 0.1 ../shim_common/shim_csv/ic2_mid1_interp_e400_t2400.csv c2_w3d.csv
```

### ③ 파일업 8개 — `tests/verify3_pileup_8_dislocations`
```bash
KERNEL_RATIO=0 STRESS_INTERP=0 SEG_TOL=500  EFFSLIP=400 A_CORE=0.1 STEP_B=100 GAP=3 N_SETTLE=16 KEEP_STRESS=1 sbatch --mem=16G run_pu.sh pu8_orig
DDM_KERNEL_PBCZ=600 KERNEL_RATIO=4 STRESS_INTERP=1 SEG_TOL=2400 EFFSLIP=400 A_CORE=0.1 STEP_B=100 GAP=3 N_SETTLE=16 KEEP_STRESS=1 sbatch --mem=16G run_pu.sh pu8_w3dp
python3 ../shim_common/pileup_post.py _run_pu8_orig  elem   400 500  0.1 ../shim_common/shim_csv/pucb8_h100_const_e400_t500.csv 49 62
python3 ../shim_common/pileup_post.py _run_pu8_w3dp interp 400 2400 0.1 ../shim_common/shim_csv/puc8_h100_interp_e400_t2400.csv 49 62
```

### ④ 프리즘 루프 — `tests/verify4_prismatic_loop_in_cylinder`
```bash
PRE_STEPS=1 KERNEL_RATIO=0 STRESS_INTERP=0 SEG_TOL=500  EFFSLIP=400 A_CORE=0.1 R_CYL=3900 L_CYL=3800 KEEP_STRESS=1 KEEP_ONLY=20,21,22,23,42,43,44,45,64,65,66,67 sbatch --mem=16G run_loop.sh lp_orig_pre
PRE_STEPS=1 KERNEL_RATIO=4 STRESS_INTERP=1 SEG_TOL=2400 EFFSLIP=400 A_CORE=0.1 R_CYL=3900 L_CYL=3800 KEEP_STRESS=1 KEEP_ONLY=20,21,22,23,42,43,44,45,64,65,66,67 sbatch --mem=16G run_loop.sh lp_w3d_pre
LOOP_AVG=1 python3 ../shim_common/loop_force.py _run_lp_orig_pre elem   400 500
LOOP_AVG=1 python3 ../shim_common/loop_force.py _run_lp_w3d_pre  interp 400 2400
```

### ⑤ Stroh 파일업 100개 — `tests/verify5_stroh_pileup_100`
```bash
ABQ_DIR=ABAQUS_nl0 VUMAT_NAME=VUMAT_DDM_multiple_DDcycle_nospin.for PRE_STEPS=1 X0_IN=1 KERNEL_RATIO=0 STRESS_INTERP=0 SEG_TOL=500 EFFSLIP=400 A_CORE=0.1 R_CYL=16000 L_CYL=100 N_NODE=2 STEP_B=200 GAP=1 N_SETTLE=64 KEEP_STRESS=1 sbatch --mem=16G run_st.sh st_orig_ns
ABQ_DIR=ABAQUS_nl0 VUMAT_NAME=VUMAT_DDM_multiple_DDcycle_w3d_nospin.for PRE_STEPS=1 X0_IN=1 DDM_KERNEL_2D=1 KERNEL_RATIO=4 STRESS_INTERP=1 SEG_TOL=2400 EFFSLIP=400 A_CORE=0.1 R_CYL=16000 L_CYL=100 N_NODE=2 STEP_B=200 GAP=1 N_SETTLE=64 KEEP_STRESS=1 sbatch --mem=16G run_st.sh st_w3d_ns
python3 ../shim_common/avg_hold.py _run_st_w3d_ns 155
PD_L=7750 python3 ../shim_common/stroh_adapt.py _run_st_w3d_ns interp 400 2400 0.1 160 16000 _eval_st_w3d_ns _run_st_w3d_ns/stress_history/avg_hold.txt
STROH_BOTH=1 python3 ../shim_common/stroh100_eval.py _eval_st_w3d_ns _eval_st_w3d_ns/eval.png 400 2400 _eval_st_w3d_ns/force.csv
```
원래 방식 런은 `elem 400 500` 으로 같은 순서를 밟습니다. 그림은 `tests/shim_common/shim_figs/stroh_figs.py <출력 폴더> <after npz> <after force csv> [<before npz> <before force csv>]` (npz = `_eval_*/eval_points.npz`).
