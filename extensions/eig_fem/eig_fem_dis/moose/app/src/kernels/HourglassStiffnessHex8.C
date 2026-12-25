#include "HourglassStiffnessHex8.h"

#include "DdmExchange.h"
#include "libmesh/elem.h"
#include "libmesh/dense_matrix.h"

registerMooseObject("DdmFeApp", HourglassStiffnessHex8);

InputParameters
HourglassStiffnessHex8::validParams()
{
  InputParameters params = Kernel::validParams();
  params.addClassDescription("Flanagan-Belytschko hourglass stiffness for one-point-integrated HEX8 elements");
  params.addRequiredParam<Real>("coefficient", "Dimensionless hourglass stiffness coefficient");
  params.addRequiredParam<Real>("modulus", "Stiffness scale, lambda + 2 mu of the material");
  params.addParam<UserObjectName>("exchange", "DdmExchange holding a per-element stiffness factor (optional)");
  params.addParam<unsigned int>("scale_index", 6, "Position of that factor in the element's row");
  return params;
}

HourglassStiffnessHex8::HourglassStiffnessHex8(const InputParameters & parameters)
  : Kernel(parameters),
    _coefficient(getParam<Real>("coefficient")),
    _modulus(getParam<Real>("modulus")),
    _exchange(isParamValid("exchange") ? &getUserObject<DdmExchange>("exchange") : nullptr),
    _scale_index(getParam<unsigned int>("scale_index"))
{
}

Real
HourglassStiffnessHex8::elementVectors()
{
  // libMesh HEX8 node order = ABAQUS C3D8 order
  static const Real xi[8][3] = {{-1, -1, -1}, {1, -1, -1}, {1, 1, -1}, {-1, 1, -1},
                                {-1, -1, 1},  {1, -1, 1},  {1, 1, 1},  {-1, 1, 1}};
  const Elem * elem = _current_elem;
  if (elem->type() != HEX8)
    mooseError("HourglassStiffnessHex8 works on HEX8 elements only");

  Real X[8][3];
  for (unsigned a = 0; a < 8; ++a)
    for (unsigned j = 0; j < 3; ++j)
      X[a][j] = elem->point(a)(j);

  // J(j,k) = d x_j / d xi_k at the centroid;  dN_a/dxi_k = xi[a][k] / 8
  RankTwoTensor J;
  for (unsigned j = 0; j < 3; ++j)
    for (unsigned k = 0; k < 3; ++k)
    {
      Real s = 0;
      for (unsigned a = 0; a < 8; ++a)
        s += X[a][j] * xi[a][k] / 8.0;
      J(j, k) = s;
    }
  const RankTwoTensor Ji = J.inverse();   // Ji(k,j) = d xi_k / d x_j

  Real b[8][3], bb = 0;
  for (unsigned a = 0; a < 8; ++a)
    for (unsigned j = 0; j < 3; ++j)
    {
      Real s = 0;
      for (unsigned k = 0; k < 3; ++k)
        s += xi[a][k] / 8.0 * Ji(k, j);
      b[a][j] = s;
      bb += s * s;
    }

  for (unsigned al = 0; al < 4; ++al)
  {
    Real G[8], gx[3] = {0, 0, 0};
    for (unsigned a = 0; a < 8; ++a)
    {
      G[a] = al == 0 ? xi[a][1] * xi[a][2]
                     : al == 1 ? xi[a][0] * xi[a][2] : al == 2 ? xi[a][0] * xi[a][1] : xi[a][0] * xi[a][1] * xi[a][2];
      for (unsigned j = 0; j < 3; ++j)
        gx[j] += G[a] * X[a][j];
    }
    for (unsigned a = 0; a < 8; ++a)
      _gamma[al][a] = G[a] - (gx[0] * b[a][0] + gx[1] * b[a][1] + gx[2] * b[a][2]);
  }
  const Real f = _exchange ? _exchange->dataOr(elem, _scale_index, 1.0) : 1.0;
  return f * _coefficient * _modulus * elem->volume() * bb / 3.0;
}

void
HourglassStiffnessHex8::computeResidual()
{
  if (!hasVectorTags())
    return;
  prepareVectorTag(_assembly, _var.number());
  const Real k = elementVectors();
  // explicit time integration (implicit = false): forces from the old displacements, like the stress kernels
  const auto & u = _is_implicit ? _var.dofValues() : _var.dofValuesOld();
  for (unsigned al = 0; al < 4; ++al)
  {
    Real q = 0;
    for (unsigned a = 0; a < 8; ++a)
      q += _gamma[al][a] * u[a];
    for (unsigned a = 0; a < 8; ++a)
      _local_re(a) += k * _gamma[al][a] * q;
  }
  accumulateTaggedLocalResidual();
}

void
HourglassStiffnessHex8::computeJacobian()
{
  prepareMatrixTag(_assembly, _var.number(), _var.number());
  const Real k = elementVectors();
  for (unsigned al = 0; al < 4; ++al)
    for (unsigned a = 0; a < 8; ++a)
      for (unsigned c = 0; c < 8; ++c)
        _local_ke(a, c) += k * _gamma[al][a] * _gamma[al][c];
  accumulateTaggedLocalMatrix();
}
