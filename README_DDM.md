# OpenDiS DDM (2026-12-09)

OpenDiS(pydis) 전위 동역학에 ABAQUS/Explicit FE(VUMAT)를 결합한 연구실 DDM 코드입니다.
**이 버전부터 심규장 선배의 개선(Cai 분포, 3차원 끝 거리, 응력 보간, r_s = 6a)이 들어간 것이 우리 코드의 기본입니다.**
원래 방식은 검증 케이스에서 비교할 때만 씁니다(예제는 개선판 고정). 해석해가 있는 검증 케이스 ①–⑤ 로 두 방식을 비교했습니다.

- 결과 슬라이드: https://claude.ai/artifact/24Lfc7QeVp8mE4KG5anck9
- 작업 기록 전체: `docs_port/COWORK_shim_improvements.md`
- 이 폴더는 검증 런을 돌린 서버(TGM) 작업 트리를 묶은 것입니다. 기준 커밋은 `docs_port/BASE_COMMIT`(43e06c7, 브랜치 `ddm-upstream-merge`)입니다.

---

## 0. 처음이면: `examples_ddm/`

| 예제 | 무엇 |
|---|---|
| `01_uniaxial_tension_frank_read` | Frank-Read 소스, 단축 인장. 전위가 이동도로 스스로 움직임. 응력–변형률, 전위 밀도 |
| `02_simple_shear_frank_read` | 같은 소스, 단순 전단 |
| `03_nucleation_tension` | 핵생성 켬. 고정된 전위 하나만 넣고 빠르게 당겨 표면에서 루프가 생기는지 확인 |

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
| 쓰는 곳 | 예제 (고정) · 검증 드라이버 기본 | 검증 드라이버에서 비교용만: `run_case.sh <n> before` (`KERNEL_RATIO=0 STRESS_INTERP=0 SEG_TOL=500`) |

- 예제(01–05)는 개선판으로 고정입니다(12/18 부터, 켜고 끄는 스위치 없음). 검증 드라이버(`tests/verify1–5`)는 옵션 없이 돌리면 개선판이고, 원래 방식은 비교용 `before` 로만 돌립니다. 이 배포본에서 기본값을 바꿨고, 줄마다 `(12/09 배포본)` 표시가 있습니다.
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
# git 에서 받을 때 (graph, ctypesgen 이 서브모듈이라 이 줄이 없으면 import 가 안 됩니다)
git clone -b ddm-standard-umat https://github.com/seong-jun-ho/OpenDiS.git && cd OpenDiS
git submodule update --init core/pydis/python/pydis/graph core/pydis/python/ctypesgen
# zip 으로 받았으면: cd OpenDiS_DDM_20261209
bash build_pydis.sh        # lib/libpydis.so 와 lib/pydis_lib.py 를 만들고 import 를 확인
python3 extensions/eig_fem/eig_fem_dis/stress_interp.py   # 보간 자체 시험 (오차 1e-13 대)
```

ExaDiS(`core/exadis`)는 DDM 에 필요 없어 넣지 않았습니다.

git 에는 예제(`examples_ddm/`)와 검증 ②·⑥ 의 입력만 들어 있습니다. 검증 ①③④⑤ 의 메쉬(파일 하나가 20–64 MB)와 규장 선배 기준 csv(`tests/shim_common/shim_csv/`)는 배포 zip 에 있습니다. 필요하면 zip 의 같은 경로에서 복사하세요.

---

## 5. 검증 케이스 다시 돌리기

```bash
bash run_case.sh <1-5> <before|after>     # before = 원래 방식, after = 개선판. Slurm 에 제출 (--local 이면 이 셸에서)
bash post_case.sh <1-5> <before|after>    # 끝난 뒤 3절 표의 숫자
```
`run_case.sh` 는 부록의 명령을 값까지 그대로 부릅니다. 앞에 환경 변수를 붙이면 그 값이 우선합니다.

---

## 5-1. ABAQUS 고르기: Explicit(VUMAT) 또는 Standard(UMAT)

런마다 `SOLVER` 로 고릅니다. 안 주면 Explicit 입니다.
세 번째로 `SOLVER=moose` 가 있습니다: Standard 와 같은 덱·UMAT 을 쓰고 평형만 MOOSE 로 풉니다(5-4 절).

```bash
SOLVER=std sbatch run.sh <태그>          # examples_ddm/ 의 예제
SOLVER=std bash run_case.sh 3 after      # 검증 케이스 (결과는 _run_<태그>_std/)
SOLVER=std bash post_case.sh 3 after
```

| | `SOLVER=exp` (기본) | `SOLVER=std` |
|---|---|---|
| 계산 | `*Dynamic, Explicit` + VUMAT | `*Static` + UMAT (덱은 `make_standard_deck.py` 가 자동으로 바꿈) |
| 응력 | 관성 때문에 진동함. 정지 구간을 평균해서 읽음 | 창마다 평형. 진동 없음 |
| 하중 | 창마다 `FEM_Du` 전부가 아니라 일부만 움직임(예제 01 은 0.7 배, 덱마다 다름) | 창마다 `FEM_Du` 그대로 |
| 손상 | 됨 | 됨 (`UMAT_DDM_standard_damage.for`) |
| 석출물(dualPhase) | 됨 | 됨 (`UMAT_DDM_standard_dualPhase.for`, 12/24) |
| 압입(indent) | 됨 | 없음 |
| 중간부터 다시 시작 | `RESUME=1` (5-3 절) | `RESUME=1` (5-3 절) |

- **Standard 덱의 hourglass 는 ENHANCED 가 기본입니다 (12/17).** C3D8R 에 사용자 재료를 쓰면 이 값을 정해 줘야 합니다. 예전에는 강성 = G 를 넣었습니다(`DDM_HOURGLASS=1` 로 되돌림, 숫자는 G 의 배율). 전위가 많은 1e15 덱에서 C3D8I 와 비교한 요소 응력 차이는 G 6.4 %, 0.005 G 6.1 %, ENHANCED 1.1 % 였습니다. 평균 응력에는 차이가 안 나타납니다.
  - 해석해와의 오차(G → ENHANCED): ① 안 지나간 쪽 0.9 / 0.7 / 0.8 → 0.5 / 0.5 / 0.7 %, 지나간 쪽 0.5 / 0.3 / 0.4 → 0.1 / 0.1 / 0.4 %. ② 평균 0.3 → 0.2 %, 최대 0.6 → 0.5 %.
  - 예제 01(10⁷ /s, ε 0.8 %)의 응력은 평균 −0.2 %, 최대 1.2 % 차이로, 같은 설정끼리 흩어지는 폭(±1.5 %) 안입니다.
- **Standard 가 나은 경우:** 하중이 느린(준정적) 런, 응력 값 자체나 해석해와의 비교가 중요한 런, 진동이 커지는 런.
- **Explicit 이 나은 경우:** 압입, 손상으로 요소가 많이 무너지는 런, 실제로 관성이 중요한 런, 예전 Explicit 결과와 비교하는 런.
- **속도는 케이스마다 다릅니다.** 같은 노드에서 쟀을 때 예제 01 은 비슷했고, 예제 04(손상, 300 사이클)는 Explicit 이 832–866 초, Standard 가 1976 초였습니다. 긴 런은 20–50 사이클만 둘 다 돌려 보고 고르세요.
- 서로 비교할 런끼리는 같은 쪽으로 맞추세요. 하중과 진동이 달라 값이 조금씩 다릅니다.

---

## 5-2. N_DD: ABAQUS 한 창에 DD 를 여러 스텝

ParaDiS DDM 의 `N_DD` 와 같습니다. `N_DD=5 sbatch run.sh <태그>` 처럼 주고, 기본은 1(매 스텝 ABAQUS)입니다. `N_STEP` 은 DD 스텝 수입니다.

- `N_DD=auto` 는 ParaDiS 의 식 `N_DD = round(L_elem / (2 rmax))` 입니다. 한 창 동안 전위가 슬립을 퍼뜨리는 폭의 1/4 넘게 못 가게 하는 값입니다(개선판은 폭 a = 400 b, rmax 20 b → 5).
- 첫 창은 항상 1 스텝입니다(ABAQUS 응력이 아직 없음, ParaDiS 와 같음).
- 창 안에서는 FE 응력장이 그대로지만, **세그먼트가 움직인 자리에서 매 스텝 다시 읽습니다**(ParaDiS 는 세그먼트마다 받은 값을 계속 씁니다).
- 창 동안의 슬립은 스텝마다 줄로 모아 `Data_segs.txt` 앞쪽에 적고, 하중은 그 스텝들의 시간을 합쳐서 당깁니다. 표면 밖 노드 정리는 창마다 한 번입니다.
- 핵생성은 스텝마다 판정하되, 창 안에서 루프가 하나 생기면 응력이 갱신될 때까지 쉽니다.
- **기본이 1 인 이유 (12/17 실측, 예제 01, 10⁷ /s, Standard, 501 스텝).** N_DD > 1 은 빠르지만 소성이 커지면 응력이 한쪽으로 낮아집니다. 같은 설정의 N_DD = 1 런끼리 흩어지는 폭은 ±1.5 % 안이었습니다.

| N_DD | 속도 | 응력 차이, ε 0.4 % | 0.5 % | 0.6 % | 0.7 % | 0.79 % |
|---|---|---|---|---|---|---|
| 5 | 3.6 배 | −0.3 % | −1.5 % | −2.2 % | −3.3 % | −4.0 % |
| 10 | 4.7 배 | −0.1 % | −1.5 % | −3.4 % | −5.0 % | −6.4 % |

## 5-3. 재개: 죽은 런 이어 가기 (12/18)

긴 런이 노드 고장 · 시간 초과로 죽으면, **같은 태그 · 같은 설정**으로 `RESUME=1` 만 붙여 다시 냅니다. 처음부터 다시 돌리지 않습니다.

```bash
RESUME=1 SOLVER=std sbatch run.sh <태그>      # Standard
RESUME=1 sbatch run.sh <태그>                 # Explicit
```

**Standard (UMAT).** `nlgeom=NO` 라 FE 가 선형이어서, 요소마다 응력 · 변형률 · 상태변수와 면 변위만 있으면 상태가 정해집니다. ABAQUS 재시작 파일은 쓰지 않습니다.
- 저장: 창 `DDM_STD_SAVE` 개(기본 10)마다 UMAT 이 `ABAQUS/umat_state.bin` 을 쓰고 차례를 넘기면, 드라이버가 출력 파일을 읽기 전에 자기 상태(`dd_state.pickle`: 전위망 · state · 카운터 · 난수)와 그 창의 FE 출력을 같이 `_run_<태그>/resume/` 에 둡니다(`commit.txt` 를 마지막에 써서 반쯤 쓴 묶음은 안 씀).
- 잇기: 새 ABAQUS 잡의 첫 창(K 증분)이 복원용입니다. 첫 증분에 면을 저장된 변위로 옮기고 응력 = 저장값 + C(변형률 − 저장 변형률), 지워진 요소(damage)는 지워진 채로. 그 뒤 창 번호를 이어서 교환합니다. 죽은 잡 파일은 `ABAQUS/before_resume_<시각>/` 으로 옮기고, 새 odb 는 다시 `ABAQUS/box.odb` 입니다(시간 0 부터, 프레임 1 = 저장된 창).
- 코드: `UMAT_DDM_standard.for`, `UMAT_DDM_standard_damage.for` (ParaDiS 의 `mk_umat_resume.py` 를 옮김), `sim_eig_fem_dis.py` 의 `_resume_save` · `_resume_load`, 예제의 `run_std.sh`.
- **MOOSE (`SOLVER=moose`, 12/24):** 같은 방법입니다. 상태 파일은 UMAT 이 쓰고 읽으며, 새 잡에서 MOOSE 가 새로 뜨고 복원 창도 보통 창처럼 풉니다(임시 호출이 s_init = 저장 응력 − C 저장 변형률 을 주므로, 면을 저장된 변위로 두면 저장된 변형률이 돌아옴). `moose_ss.csv` 는 저장된 창까지 되돌려 놓고 이어 씁니다. `RESUME=1 SOLVER=moose sbatch run.sh <태그>`.

**Explicit (VUMAT).** 동적이라 속도까지 필요하므로 ABAQUS 재시작 파일로 이어 갑니다(`abaqus … recover`, 같은 odb 에 이어 씀).
- 저장: `run.sh` 가 덱의 `*Restart` 를 창 `DDM_VX_SAVE` 개(기본 10)마다 쓰게 바꿉니다(overlay). 재시작 시점은 창 가운데 아무 데나 떨어지므로, 드라이버는 창을 넘길 때마다 상태와 그 창의 입력(`Data_segs.txt` · `rn_matrix.txt` · `FEM_deltaU.txt`)을 `_run_<태그>/resume_x/w_<창>/` 에 둡니다(최근 `DDM_VX_RING` 개, 기본 35).
- 잇기: VUMAT 이 교환 기록(`ABAQUS/ddm_exchange_log.txt`)에서 재시작 증분이 든 창을 찾아 그 창의 입력을 다시 읽고(교환 없이), 창 번호를 `ABAQUS/vx_resume.txt` 에 적습니다. 드라이버는 그 창의 상태부터 갑니다.
- **시계:** `recover` 뒤 VEXTERNALDB 의 시각(`r_Array(1)`)은 0 부터 다시 세고 VUMAT 의 `TOTALTIME` 은 재시작 시각부터 이어집니다(ParaDiS 에서 재개 뒤 결과를 망친 그 어긋남). VUMAT 이 첫 증분 끝에서 차이를 재서 더합니다.
- 코드: VUMAT 7 종에 `abaqus/mk_vumat_resume_vx.py` 로 넣음(교환 기록 말고는 재개하지 않는 런의 숫자가 그대로), `abaqus/run_abaqus.py` (`DDM_VX_RESUME=1` 이면 `recover`), `sim_eig_fem_dis.py` 의 `_vx_save` · `_resume_load`, 예제의 `run.sh`.

**검증 (12/18).** 같은 설정의 무중단 런과 비교. 무중단 런 둘끼리도 바이트까지 같습니다(결정론적).

| 예제 · FE | 죽은 스텝 → 이어간 창 | 무중단 런과 |
|---|---|---|
| 01 인장 · Standard | 30 → 30 | DD 40 스텝 · 응력 · 변위 비트 동일 |
| 01 인장 · Standard | 27 → 20 | 비트 동일 |
| 03 핵생성 · Standard | 335 → 330 | DD 24 스텝 비트 동일, 그 뒤 반올림 차(FE 응력 1e-8 상대에서 시작), 응력–변형률은 출력 자릿수까지 같음 |
| 04 damage · Standard | 235 → 230 | 지워진 요소 수 같음(창 240 · 250 · 260: 44 · 44 · 65), 응력 차 2.5e-7 MPa |
| 01 인장 · Explicit | 30 → 창 30 가운데(재시작 3.001e-3) | DD 40 스텝 · 응력 비트 동일 |
| 03 핵생성 · Explicit | 397 → 창 397 가운데(재시작 4.000e-2) | 핵생성 시점 같음(403 · 408 · 416), DD 14 스텝 비트 동일, 그 뒤 반올림 차(411 스텝 1e-6 b → 1e-4 b), 응력–변형률 같음 |
| 04 damage · Explicit | 236 → 창 230 가운데(재시작 2.300e-2) | DD 260 스텝 비트 동일, 지워진 요소 수 같음(8 → 26) |

- Standard 03 · 04 가 비트 동일이 아닌 것은 복원 응력 σ = σ저장 + C(ε − ε저장) 의 반올림 때문입니다(1e-8 상대). Explicit 03 의 작은 차이는 원인을 따로 확인하지 않았습니다.
- **12/22–12/24 사이 Standard 재개는 첫 스텝에서 죽었습니다.** 12/22 에 rn_check 를 Python 으로 옮긴 뒤(`apply_rn_check`)로는 그 창의 `rn_matrix.txt` · `Data_segs.txt` 도 있어야 하는데, 재개 묶음에 없었습니다(`FileNotFoundError: ABAQUS/rn_matrix.txt`). 12/24 부터 `_resume_save` 가 둘을 같이 두고 `run_std.sh` 가 되돌립니다. 그 전에 만든 `resume/` 로는 이어갈 수 없습니다(`run_std.sh` 가 경고).

**검증 (12/24, 지금 코드, 예제 기본 설정).** 무중단 런과 비교.

| 예제 · FE | 죽은 스텝 → 이어간 창 | 무중단 런과 |
|---|---|---|
| 01 인장 · MOOSE | 35 → 30 | 60 창 응력 · 변위 비트 동일 |
| 03 핵생성 · MOOSE | 335 → 330 | 360 창까지 응력 · 변위 비트 동일, 전위 출력(Dis_Segs 331–359) 같음, 핵생성 시점(342) 같음 |
| 04 damage · MOOSE | 235 → 230 | 지워진 요소 수 같음(창 240 · 250 · 260 · 270: 47 · 57 · 71 · 73), 응력 차 1e-8 MPa(출력 끝자리) |
| 01 인장 · Standard | 35 → 30 | 창 번호를 맞추면 응력 차 1e-8 MPa(odb 자릿수), 면 변위 · DD 밀도 같음 |
| 03 핵생성 · Standard | 335 → 330 | 30 창 응력 같음, 핵생성 342 · 359 같음, 노드 수 같음 |

- MOOSE 는 처음에 03 에서 창 342(재개 뒤 첫 핵생성)부터 갈라졌습니다(끝 0.19 %). 재개끼리는 비트까지 같아서 결정론적이었고, ABAQUS 재개는 같은 자리에서 안 갈라졌습니다. 래퍼가 들고 있는 요소 변형률과 UMAT 이 저장하는 값(STRAN + DSTRAN)이 마지막 비트에서 다를 수 있어서, 래퍼가 자기 값을 `moose_state.bin` 에 같이 저장해 되돌리게 하니 갈라지지 않았습니다(복원 창에서는 MOOSE 를 부르지 않음, 5-4 절).
- 덱의 `*Restart` 카드는 띄우기 전에 들어가야 합니다(런 중에는 못 바꿈). 12/18 전에 만든 Explicit 런은 재개할 수 없습니다.

---

## 5-4. FE 를 MOOSE 로: `SOLVER=moose` (12/23)

ABAQUS 대신 MOOSE 로 FE 를 풉니다. **Standard 판과 같은 덱·같은 UMAT**(고치지 않음)을 쓰고, 증분마다의 평형만 MOOSE 가 합니다. DD 쪽(드라이버·`prod_protocol.py`·교환 파일·플래그)은 그대로입니다. 예제 01–05 와 재개(`RESUME=1`, 5-3 절)가 됩니다(04 · 05 · 재개는 12/24).

```bash
SOLVER=moose sbatch run.sh <태그>                    # examples_ddm/01–05
RESUME=1 SOLVER=moose sbatch run.sh <태그>           # 죽은 런 잇기 (5-3 절)
DDM_FE=moose python3 <드라이버>.py                   # 직접 부를 때: run_fe(state) 가 DDM_FE 를 봄 (기본 abaqus)
```

어떻게 붙어 있나 (`extensions/eig_fem/eig_fem_dis/moose/`):

| 파일 | 하는 일 |
|---|---|
| `../fe_backend.py` | `run_fe(state)`: `state["fe_backend"]` 또는 `DDM_FE` 가 `abaqus`(기본)면 `run_abaqus`, `moose` 면 `run_moose` |
| `run_moose.py` | Standard 덱(`box.inp`)에서 MOOSE 메시·덱을 만들고(`make_moose_deck.py`) UMAT 에 맞는 실행 파일을 ABAQUS/ 폴더에서 띄움: `UMAT_DDM_standard.for` → `ddm_std_moose`, `_damage` → `ddm_std_moose_damage`, `_dualPhase` → `ddm_std_moose_dualPhase` |
| `ddm_std_moose.f90` | UMAT 파일을 그대로 링크해 ABAQUS/Standard 처럼 부르는 프로그램: 증분마다 UEXTERNALDB(LOP=1) → UAMP → UMAT → UEXTERNALDB(LOP=2). 평형은 상주 MOOSE 프로세스에 맡김(아래) |
| `app/`, `deck_template.i`, `build_moose.sh` | 규장 선배의 MOOSE 앱(DdmExchange, ExchangePrestressEigenstrain, DdmExchangeLoad, HourglassStiffnessHex8)과 덱, 설치·빌드 (DD_MOOSE_test_cases 12/02 의 `fe_moose/` 에서 정적 모드만). 12/24 에 ExchangeScaledElasticityTensor(요소별 강성 배율) 추가 |
| `../abaqus/make_dualphase_umat.py` | `UMAT_DDM_standard.for` 에 석출물 VUMAT 규칙을 넣어 `UMAT_DDM_standard_dualPhase.for` 를 만듦 (05, ABAQUS Standard 도 이것을 씀) |

- 한 증분: UMAT 을 Δε = −ε_n 으로 한 번 임시 호출해 "총변형률 0 일 때의 응력" s_init 을 얻고, MOOSE 가 div(C:ε(u) + s_init) = 0 을 윗면 변위(UAMP 진폭)와 함께 풀어 요소 변형률 ε_n+1 을 돌려주면, UMAT 을 Δε = ε_n+1 − ε_n 으로 다시 불러 확정합니다(규장 선배 `ddm_static.f90` 방식). MOOSE 는 런 내내 한 프로세스이고 강성행렬 분해를 재사용합니다.
- 요소: HEX8 1점 적분 + Flanagan–Belytschko 강성 hourglass(계수 1e-3 (λ+2μ)). ABAQUS 덱은 C3D8R + `hourglass=ENHANCED` 라 hourglass 처리는 다릅니다.
- `ddm_std_moose.log`: 증분마다 UMAT 응력과 MOOSE 응력의 최대 차이. spin(`DDM_STD_SPIN=1`)이면 UMAT 의 응력 갱신이 C 에 작은 회전이 붙은 것이라 0 이 아닙니다(예제 01 에서 최대 1.4e-3 MPa).
- 응력–변형률: odb 대신 `ABAQUS/moose_ss.csv`(창마다 윗면 변위와 요소 응력의 부피 평균) → `examples_ddm/extract_ss_moose.py`. 면에만 힘이 걸리면 부피 평균 응력 = 반력 합 / 면적입니다.
- **damage (04):** UMAT 이 SDV34 를 0 으로 만든 요소는 ABAQUS 처럼 그 증분 끝에 지워집니다. 다음 증분부터 UMAT 을 안 부르고 응력 0, MOOSE 에서는 그 요소의 강성(탄성·hourglass)에 1e-6 을 곱합니다(ABAQUS 는 요소를 아예 빼지만, MOOSE 는 남겨 두고 강성만 거의 없앰). 요소별 배율은 `moose_prestress.csv` 의 7 번째 수입니다. `ddm_std_moose.log` 마지막 열이 지워진 요소 수입니다.
- **재개:** UMAT 이 상태를 복원하는 첫 창에서는 MOOSE 를 부르지 않습니다. 첫 증분에 저장된 변형률을 그대로 넘겨(응력 = 저장 응력, 정확히) 나머지 증분은 아무것도 안 바꿉니다(ABAQUS 의 뉴턴이 거기서 하는 일). 래퍼의 요소 변형률은 저장 창마다 `moose_state.bin` 에 비트 그대로 두고 재개 때 되돌립니다(5-3 절).
- **석출물 (05):** 재료가 둘이면(기지·석출물) `make_moose_deck.py` 가 요소별 상수 `props_elem.txt` 를 만들어 UMAT 에 요소마다 자기 재료 상수를 넘깁니다. E · ν 는 재료끼리 같아야 합니다(MOOSE 재료는 하나). 석출물 규칙: PROPS(3) = 0 이면 그 요소엔 슬립이 안 들어가고 세그먼트가 연결되지 않으며 그 안의 노드는 flag 7, PROPS(4) 는 `Output_stress` 9 번째 열(`READ_MOBFLAG=1` 이 읽음).

처음 한 번 설치 (TGM 에서 잰 값: 3 코어 51 분, Miniforge + conda 환경 9.0 GB, MOOSE 소스·빌드 1.6 GB):

```bash
cd extensions/eig_fem/eig_fem_dis/moose
MOOSE_DEV=$HOME/moose_dev sbatch build_moose.sh     # Miniforge, MOOSE(커밋 3904c64d), conda 환경 moose, 앱 ddm_fe-opt
bash build_wrapper.sh                               # ddm_std_moose, _damage, _dualPhase (ifort: UMAT 이 IFPORT 를 씀)
```

다른 곳에 깔았으면 `DDM_MOOSE_APP`(앱 경로), `DDM_MOOSE_CONDA`(Miniforge 경로)를 주세요.

예제 01 (150 사이클, erate 1e7, K = 10, spin 1) ABAQUS Standard 와 비교 (12/23):
- 같은 변형률에서 응력 차이: ε 0.28 % 까지 최대 0.07 %. 그 뒤(DD 궤적이 갈라진 뒤)는 곡선의 톱니가 어긋나 최대 0.63 % (ε 0.293 %, 1.26 MPa). 전 구간 평균 −0.02 %, rms 0.10 %.
- 창 1–80 은 하중 이력이 같아 창별 응력 차이 0.04 % 이내. 노드 수는 사이클 19 부터 하나씩 달라지고, DD 시간 간격이 사이클 82 부터 달라져 그 뒤로는 창당 하중이 갈라집니다(같은 변형률로 비교해야 함).
- 끝(사이클 149): 노드 90 → 87, 밀도 9.24e13 → 8.97e13 m⁻². 시간은 ABAQUS 317 s, MOOSE 293–382 s(같은 런을 두 번, 노드에 따라 다름).

예제 02–05 ABAQUS Standard 와 비교 (12/24, 같은 설정 한 쌍씩: 02 · 04 · 05 는 erate 1e7 · 1500 창, 03 은 기본 1.5e8 · 500 창). 같은 변형률에서 MOOSE − ABAQUS:

| 예제 | 탄성 · 초기 | 그 뒤 | 그 밖 |
|---|---|---|---|
| 02 전단 | −1.5 % (첫 창부터 일정) | −1.5 % 그대로 (γ 2.5 % 까지 최대 1.7 %) | 아래 hourglass |
| 03 핵생성 | ε 6 % 까지 차이 0.000 % | 핵생성 뒤 최대 1.65 % (ε 7.76 %) | 첫 핵생성 둘 다 사이클 222, 222–272 의 8 번 중 7 번이 같은 사이클 |
| 04 damage | 첫 삭제 전 같음 | −2.3 % 안팎 (ε 0.8–3.1 % 최대 2.5 %; 삭제가 몰리는 ε 0.32 % 에서 5.8 %, ε 0.30 % 에서 지워진 수 ABAQUS 138 · MOOSE 152) | 지워진 요소: 첫 삭제 둘 다 창 35, 창 50 에 55 · 55, 끝 162 · 161 |
| 05 석출물 | ε 0.93 % 까지 최대 0.70 % | 끝부분 최대 2.35 % (DD 궤적이 갈라진 뒤) | 둘 다 Output_stress 9 열(이동도 플래그)을 읽음 |

- **02 · 04 의 일정한 차이는 hourglass 처리 차이입니다.** 둘 다 굽힘이 섞입니다(02 는 옆면 자유인 전단, 04 는 요소가 지워져 구멍 난 몸체). 같은 FE 안에서 hourglass 만 바꿔도 비슷하게 움직입니다. 02 의 창 1 응력은 ABAQUS ENHANCED 4.767 / 1 G 4.806 / 0.01 G 4.689, MOOSE 1e-3 4.693 / 1e-2 4.734 / 1e-1 4.939 (윗면 0.25 b 당 MPa)라 MOOSE 기본값이 ABAQUS 0.01 G 와 0.1 % 안에서 겹칩니다. 04 도 ABAQUS 0.01 G 가 ENHANCED 보다 2.2–3.8 % 낮아 MOOSE 기본값(1.9–3.3 % 낮음)과 겹치고, MOOSE 1e-2 는 ABAQUS 1 G 와 겹칩니다. 순수 탄성(전위 없음) 전단의 연속체 값은 2차 요소 30³ 로 4.949, MOOSE 판 요소(1점 HEX8 + 1e-3, 10³)는 4.965 입니다.
- 01 인장처럼 요소 크기에서 변형이 고른 경우엔 hourglass 가 안 걸려 차이가 없습니다(5-4 절 위, 12/23).
- 걸린 시간(1 CPU): 02 ABAQUS 1693 s / MOOSE 2164 s, 03 441 / 642 s, 04 1126 / 2372 s, 05 1849 / 2276 s (ABAQUS 는 라이선스 대기 포함).

아직 안 되는 것: MOOSE 여러 프로세스, 재료마다 E · ν 가 다른 덱, 덱이 C3D8R/C3D8 이 아니거나 `*Boundary` 가 대칭·고정·값 지정(진폭은 값 1)이 아닌 경우.


## 5-5. DD 를 ParaDiS 로: `DD=paradis` (12/29, 예제 01)

예제 01 은 같은 문제를 ParaDiS DD 로도 돌릴 수 있습니다. FE 는 OpenDiS 쪽과 같은 `SOLVER` 로 고릅니다(`std` = Abaqus/Standard, `moose` = MOOSE).

```bash
DD=paradis SOLVER=moose N_STEP=150 sbatch -c 3 run.sh <태그>                  # 또는 SOLVER=std
RESUME=1 DD=paradis SOLVER=moose N_STEP=<새 끝 사이클> sbatch -c 3 run.sh <태그>   # 재개: resume/commit.txt 다음 사이클부터
```

- **같은 문제:** 이 예제의 덱(`ABAQUS/box.inp`)과 초기 구조(`frank_read_sources.data`)는 ParaDiS `cmp_frs` 케이스와 바이트까지 같습니다. 케이스를 만들 때마다 `cmp` 로 확인하고, 다르면 멈춥니다. 결합 설정도 이 예제와 같습니다(Cai a = 400 b, 4a 에서 자름, r_s = 6a, FE 응력 보간, 창당 K = 10 증분, ENHANCED hourglass, nlgeom NO).
- **ParaDiS 쪽:** 우리 ParaDiS v3 static(MATLAB 드라이버 `DDM_Linux_v1_static` + ParaDiS + Standard UMAT)입니다. FE 가 moose 면 이 레포의 `ddm_std_moose.f90` 를 `-DDDM_PARADIS` 로 묶은 것을 씁니다. ParaDiS 트리와 케이스 스크립트는 이 레포 밖에 있습니다. `PARADIS_PLATFORM`(기본 `~/platform_1225`)에 `ParaDiS/`, `mk_paradis_case.sh`, `run_paradis_case.sh`, `run_paradis_resume.sh` 가 있어야 합니다.
- **결과:** ParaDiS 케이스 폴더 `$PARADIS_PLATFORM/ParaDiS/tests/od01_<태그>_results` 에 쌓이고, `_run_<태그>` 는 그 폴더로 가는 링크입니다. `ss.csv` · `ss.png` 는 OpenDiS 쪽과 같은 열, 같은 추출기로 만듭니다.
- **안 되는 것:** Explicit(`SOLVER=exp`)은 ParaDiS 쪽에 이 문제의 Explicit 케이스가 없어 안 됩니다. 예제 02–05 도 ParaDiS 케이스가 아직 없습니다.
- **ABAQUS 칸의 마지막 프레임:** ParaDiS UMAT 은 마지막 증분에서 다음 사이클을 기다리다 잡과 함께 끝납니다. 그래서 odb 에 마지막 프레임(10 창마다 하나)이 없습니다. MOOSE 칸은 창마다 다 있습니다. `SOLVER=std` 를 재개하면 새 odb 가 재개 지점부터라 `ss.csv` 도 거기부터입니다.
- **ParaDiS 의 한계:** 이 문제에서 ParaDiS 는 ε ≈ 0.32 %(사이클 ~150)에서 DD 시간 간격이 무너집니다(FE 와 무관). 그 뒤 구간은 비교에 쓰지 마세요.

검증 (12/29, erate 1e7): 이 입구로 돌린 런을 같은 설정으로 바깥 플랫폼(`ddm_run.sh`)에서 돌린 런과 사이클별로 비교했습니다. 소성변형률(`properties/alleps`), FE 응력(`properties/total_stress`), MOOSE 창별 응력(`moose_ss.csv`)이 모든 행에서 같았습니다.
- 20 사이클: MOOSE, ABAQUS 둘 다 같음.
- MOOSE 를 20 사이클에서 재개해 30 까지: 무중단 런과 1–30 모두 같음.

---

## 6. 꼭 알아야 할 것

1. **첫 스텝의 슬립 (12/17 고침).** 12/17 이전 코드에서는 첫 스텝의 슬립과 하중이 ABAQUS 에 들어가지 않았습니다.
   - ABAQUS 는 첫 증분에서 계산하기 전에 먼저 차례를 넘기고 첫 `Data_segs.txt` 를 기다립니다. 예전 코드는 이 신호를 "첫 창이 끝났다" 로 읽어, 다음 스텝이 파일을 덮어썼습니다.
   - 지금은 첫 스텝 전에 그 차례를 한 번 기다립니다(`sim_eig_fem_dis.py` 의 `step_begin`, `DDM_Linux_v0.m` 이 루프 전에 하는 것과 같음).
   - `PRE_STEPS=1` (처음에 움직이지 않는 스텝 하나) 은 그때의 우회 방법입니다. 예전 런의 명령을 그대로 남기려고 두었고, 지금 코드에는 필요하지 않습니다.
   - `X0_IN=1` 은 별개입니다. 표면에서 들어올 전위를 원통 밖이 아니라 표면 5 b 안쪽에서 기다리게 합니다(⑤).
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
5. **핵생성 금지 영역 (12/17 고침).** FEM 쪽은 전위 세그먼트 가까이의 요소를 SDV14 = 1 로 표시하고(움직였는지와 무관), 그 표면 요소에는 응력 대신 1.0 을 써서 핵생성을 막습니다. 자리를 기억하는 기능은 없고, 전위가 떠나면 다시 열립니다.
   - 12/17 이전 개선판은 이 반경이 슬립을 뿌리는 컷 4a = 1600 b 와 같아서, 1000 b 상자에 전위가 하나라도 있으면 핵생성이 0 이 됐습니다.
   - 지금은 a(= 400 b) 안만 막습니다. 나머지 컷 안은 SDV14 = 2 이고 핵생성이 됩니다(`make_nucblock.py`, ParaDiS 쪽 `mk_nucblk.py` 를 옮긴 것). 다른 반경은 `DDM_NUC_BLOCK_R` (b). 슬립을 넣는 방식은 그대로입니다.
   - 핵생성 루프가 FEM 에 까는 소성변형 총량은 개선판이 정확합니다. 루프 하나를 강제로 넣고 odb 에서 εᵖ = LE − C⁻¹:σ 를 부피적분해 b·A_loop 과 비교했습니다(`tests/test26_nuc_fem`).
     - 원래 방식은 요소를 통째로 집어 정수 개로 양자화됩니다. 0.956–1.324 배로, 루프 크기·격자 위치·표면 거리에 따라 달라집니다(R 50 b 에서 1.32 배, 표면 50 b 안쪽에서 1.08 배).
     - 개선판은 세그먼트마다 실제로 집힌 요소의 (가중치 × 부피) 합으로 나눠서, 여덟 경우 모두 1.002 배였습니다.
6. **시간**(1 CPU, ABAQUS cpus=1, 노드가 한가할 때)
   - 검증 ①: 약 2–3 시간(`run_c1.sh` 제한을 4 시간으로 늘림), ②: 1–2 시간, ③: 약 1 시간, ④: 2–3 시간(원래 방식 2.2, 개선판 2.9 시간), ⑤: 런 하나에 4.5–5 시간.
   - 예제: `examples_ddm/README.md` 참고.

---

## 7. FEM 에 보내는 슬립: 고친 네 가지 (12/16–12/17)

스위치 없이 항상 적용됩니다.

1. **remesh·충돌 때 빠지던 슬립.** 예전에는 스텝이 끝난 뒤 남은 세그먼트만 적어서, 그 스텝에 나뉘거나 없어진 세그먼트가 쓸고 간 면적이 빠졌습니다. 이제 `Data_segs.txt` 앞쪽에 topology 전의 움직임과 topology 가 노드를 옮긴 몫을 적고, 최종 구조는 슬립 0 으로 적습니다(`eig_fem_dis/topo_slip.py`).
2. **슬립의 크기.** FEM 쪽은 크기를 길이 × 중심 이동 거리로 셉니다. 비스듬히 움직이면 실제 면적보다 1/sin(각도) 배 큽니다. 보낼 때 면적 / (길이 × 거리) 를 곱해 둡니다.
3. **첫 스텝의 슬립.** 6절 1.
4. **시편 밖에서 쓸고 간 슬립.** 노드는 한 스텝 안에서 표면을 지나칠 수 있고, 그 부분의 슬립까지 안쪽 요소에 들어갔습니다. 이제 줄마다 쓸고 간 면적 중 메쉬 안에 있는 비율을 재서 곱합니다(`eig_fem_dis/inside_mesh.py`; 점을 품은 요소가 있는지로 판정하므로 상자·기둥·기공에 모두 됨). 예제 01(10⁷ /s, ε 0.8 %)에서 소성변형률의 0.9 % 였습니다. 로그의 `inside_mesh:` 줄에 스텝마다 뺀 비율이 나옵니다.

- 검증: `tests/topo_slip/test_topo_slip.py` (면적), `test_inside.py` (안쪽 비율), `tests/verify6_slip_area` (하중 없는 상자에서 세그먼트 하나를 90–5° 로 움직여 늘어난 길이를 이론값과 비교; `sbatch run_angles.sh std 1`, 표면에 걸친 시험은 앞에 `CENTRE="500 30 -20"`).
- UMAT 두 개(`UMAT_DDM_standard.for`, `..._damage.for`)는 Abaqus/Standard 가 첫 증분에 `UEXTERNALDB(LOP=1)` 을 두 번 부르는 것을 한 번으로 셉니다. 예전에는 첫 창 슬립의 1/K 가 빠졌습니다.
- 하중 함수 UAMP 는 `UEXTERNALDB(LOP=1)` 보다 먼저 불려서, 창의 첫 증분이 이전 창의 하중으로 당겼습니다. 이제 UAMP 가 먼저 불리면 그때 교환을 합니다. 하중이 일정한 런은 영향이 없고, 스텝마다 바뀌는 런(N_DD 의 첫 창, dt 가 변하는 런)에서 어긋나던 것입니다.

---

## 7-1. 새로 생기거나 바뀐 파일 (12/09)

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
