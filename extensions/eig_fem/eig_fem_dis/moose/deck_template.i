# DDM FE side in MOOSE, static, ONE PROCESS FOR THE WHOLE RUN (fe_moose/src/ddm_static.f90 with DDM_MOOSE_MODE=static).
# Every time step is one exchange window:  static equilibrium of  sigma = C : eps(u) + s_init,
# HEX8, one-point integration + hourglass stiffness, small strain.
#   s_init and the top displacement of the window come from the DdmExchange user object (files moose_prestress.csv, moose_go)
#   reuse = true : the LU factorisation of the first step is reused in every later step (the matrix does not change;
#                  when it does -- an element deleted by the damage UMAT -- the old LU only preconditions the Krylov
#                  solve, and is rebuilt after reuse_preconditioner_max_linear_its iterations)
#   (12/24/2026, OpenDiS) values_per_element = 7: the pre-stress (6) and the element's stiffness factor, 1 or, for an
#                  element the damage UMAT deleted, a small number (ExchangeScaledElasticityTensor, HourglassStiffnessHex8)
#   watch_pid    : process id of the wrapper; MOOSE ends when that process is gone
# Time has no meaning here (dt = 1 per window).  Nothing is carried from one step to the next.
watch_pid = 0
reuse = true
hg = 1e-3
hg_modulus = 103715.0      # lambda + 2 mu for E 70000, nu 0.33

[GlobalParams]
  displacements = 'disp_x disp_y disp_z'
[]

[Mesh]
  [gen]
    type = GeneratedMeshGenerator
    dim = 3
    nx = 8
    ny = 8
    nz = 8
    xmin = -2000
    xmax = 2000
    ymin = -2000
    ymax = 2000
    zmin = -2000
    zmax = 2000
    elem_type = HEX8
  []
  [pin_xy]
    type = ExtraNodesetGenerator
    input = gen
    new_boundary = pin_xy
    coord = '0 0 -2000'
  []
  [pin_x]
    type = ExtraNodesetGenerator
    input = pin_xy
    new_boundary = pin_x
    coord = '0 2000 -2000'
  []
[]

[Variables]
  [disp_x]
  []
  [disp_y]
  []
  [disp_z]
  []
[]

[Kernels]
  [sx]
    type = StressDivergenceTensors
    variable = disp_x
    component = 0
  []
  [sy]
    type = StressDivergenceTensors
    variable = disp_y
    component = 1
  []
  [sz]
    type = StressDivergenceTensors
    variable = disp_z
    component = 2
  []
  [hx]
    type = HourglassStiffnessHex8
    variable = disp_x
    coefficient = ${hg}
    modulus = ${hg_modulus}
    exchange = exchange
    scale_index = 6
  []
  [hy]
    type = HourglassStiffnessHex8
    variable = disp_y
    coefficient = ${hg}
    modulus = ${hg_modulus}
    exchange = exchange
    scale_index = 6
  []
  [hz]
    type = HourglassStiffnessHex8
    variable = disp_z
    coefficient = ${hg}
    modulus = ${hg_modulus}
    exchange = exchange
    scale_index = 6
  []
[]



[Materials]
  [elasticity]
    type = ExchangeScaledElasticityTensor
    exchange = exchange
    scale_index = 6
    youngs_modulus = 70000
    poissons_ratio = 0.33
  []
  [pre]
    # eigenstrain = -C^-1 : s_init   ->   stress = C : eps + s_init
    type = ExchangePrestressEigenstrain
    eigenstrain_name = pre_eigenstrain
    exchange = exchange
  []
  [strain]
    type = ComputeSmallStrain
    eigenstrain_names = pre_eigenstrain
  []
  [stress]
    type = ComputeLinearElasticStress
  []
[]

[UserObjects]
  [exchange]
    # waits for moose_go at the beginning of every step, then reads its load and moose_prestress.csv
    type = DdmExchange
    values_per_element = 7
    watch_pid = ${watch_pid}
    execute_on = TIMESTEP_BEGIN
  []
[]

[Functions]
  [top_load]
    type = DdmExchangeLoad
    exchange = exchange
  []
[]

[BCs]
  [bottom_z]
    type = DirichletBC
    variable = disp_z
    boundary = back
    value = 0
  []
  [top_z]
    type = FunctionDirichletBC
    variable = disp_z
    boundary = front
    function = top_load
  []
  [pin_xy_x]
    type = DirichletBC
    variable = disp_x
    boundary = pin_xy
    value = 0
  []
  [pin_xy_y]
    type = DirichletBC
    variable = disp_y
    boundary = pin_xy
    value = 0
  []
  [pin_x_x]
    type = DirichletBC
    variable = disp_x
    boundary = pin_x
    value = 0
  []
[]

[AuxVariables]
  [e_xx]
    order = CONSTANT
    family = MONOMIAL
  []
  [e_yy]
    order = CONSTANT
    family = MONOMIAL
  []
  [e_zz]
    order = CONSTANT
    family = MONOMIAL
  []
  [e_xy]
    order = CONSTANT
    family = MONOMIAL
  []
  [e_yz]
    order = CONSTANT
    family = MONOMIAL
  []
  [e_zx]
    order = CONSTANT
    family = MONOMIAL
  []
  [s_xx]
    order = CONSTANT
    family = MONOMIAL
  []
  [s_yy]
    order = CONSTANT
    family = MONOMIAL
  []
  [s_zz]
    order = CONSTANT
    family = MONOMIAL
  []
  [s_xy]
    order = CONSTANT
    family = MONOMIAL
  []
  [s_yz]
    order = CONSTANT
    family = MONOMIAL
  []
  [s_zx]
    order = CONSTANT
    family = MONOMIAL
  []
[]

[AuxKernels]
  [e_xx]
    type = RankTwoAux
    variable = e_xx
    rank_two_tensor = total_strain
    index_i = 0
    index_j = 0
    execute_on = timestep_end
  []
  [e_yy]
    type = RankTwoAux
    variable = e_yy
    rank_two_tensor = total_strain
    index_i = 1
    index_j = 1
    execute_on = timestep_end
  []
  [e_zz]
    type = RankTwoAux
    variable = e_zz
    rank_two_tensor = total_strain
    index_i = 2
    index_j = 2
    execute_on = timestep_end
  []
  [e_xy]
    type = RankTwoAux
    variable = e_xy
    rank_two_tensor = total_strain
    index_i = 0
    index_j = 1
    execute_on = timestep_end
  []
  [e_yz]
    type = RankTwoAux
    variable = e_yz
    rank_two_tensor = total_strain
    index_i = 1
    index_j = 2
    execute_on = timestep_end
  []
  [e_zx]
    type = RankTwoAux
    variable = e_zx
    rank_two_tensor = total_strain
    index_i = 2
    index_j = 0
    execute_on = timestep_end
  []
  [s_xx]
    type = RankTwoAux
    variable = s_xx
    rank_two_tensor = stress
    index_i = 0
    index_j = 0
    execute_on = timestep_end
  []
  [s_yy]
    type = RankTwoAux
    variable = s_yy
    rank_two_tensor = stress
    index_i = 1
    index_j = 1
    execute_on = timestep_end
  []
  [s_zz]
    type = RankTwoAux
    variable = s_zz
    rank_two_tensor = stress
    index_i = 2
    index_j = 2
    execute_on = timestep_end
  []
  [s_xy]
    type = RankTwoAux
    variable = s_xy
    rank_two_tensor = stress
    index_i = 0
    index_j = 1
    execute_on = timestep_end
  []
  [s_yz]
    type = RankTwoAux
    variable = s_yz
    rank_two_tensor = stress
    index_i = 1
    index_j = 2
    execute_on = timestep_end
  []
  [s_zx]
    type = RankTwoAux
    variable = s_zx
    rank_two_tensor = stress
    index_i = 2
    index_j = 0
    execute_on = timestep_end
  []
[]

[VectorPostprocessors]
  [elem]
    type = ElementValueSampler
    variable = 'e_xx e_yy e_zz e_xy e_yz e_zx s_xx s_yy s_zz s_xy s_yz s_zx'
    sort_by = id
    execute_on = timestep_end
  []
[]

[Executioner]
  type = Transient
  solve_type = NEWTON
  petsc_options_iname = '-pc_type'
  petsc_options_value = 'lu'
  nl_rel_tol = 1e-10
  nl_abs_tol = 1e-8
  # the stiffness matrix never changes: keep the factorisation of the first step
  reuse_preconditioner = ${reuse}
  reuse_preconditioner_max_linear_its = 20
  dt = 1
  dtmin = 1                # a failed solve ends the run instead of being repeated with a smaller step
  num_steps = 2000000000
  [Quadrature]
    order = FIRST
  []
[]

[Outputs]
  console = true
  print_linear_residuals = false
  perf_graph = false
  [csv]
    # <file_base>_elem_<step>.csv every step (the wrapper reads and removes it)
    type = CSV
    precision = 16
  []
[]
