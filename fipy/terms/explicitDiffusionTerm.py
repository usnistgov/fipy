__docformat__ = 'restructuredtext'

from fipy.terms.abstractDiffusionTerm import _AbstractDiffusionTerm

__all__ = ["ExplicitDiffusionTerm"]

class ExplicitDiffusionTerm(_AbstractDiffusionTerm):
    r"""
    The discretization for the `ExplicitDiffusionTerm` is given by

    .. math::

       \int_V \nabla \cdot (\Gamma\nabla\phi) dV \simeq \sum_f \Gamma_f
       \frac{\phi_A^\text{old}-\phi_P^\text{old}}{d_{AP}} A_f

    where :math:`\phi_A^\text{old}` and :math:`\phi_P^\text{old}` are the old values of the
    variable. The term is added to the RHS vector and makes no contribution to
    the solution matrix.

    Coupled scalar equations must evaluate explicit diffusion on the
    individual field before adding it to the RHS (issue #755).

    >>> from fipy import (Grid1D, CellVariable, TransientTerm,
    ...                   ExplicitDiffusionTerm, serialComm, numerix)
    >>> mesh = Grid1D(nx=3, communicator=serialComm)
    >>> v = CellVariable(mesh=mesh, value=[1., 2., 3.])
    >>> w = CellVariable(mesh=mesh, value=[3., 2., 1.])
    >>> eq = ((TransientTerm(var=v) == ExplicitDiffusionTerm(var=v))
    ...       & (TransientTerm(var=w) == ExplicitDiffusionTerm(var=w)))
    >>> eq.solve(dt=0.1)
    >>> print(numerix.allclose(v, [1.1, 2., 2.9]))
    True
    >>> print(numerix.allclose(w, [2.9, 2., 1.1]))
    True

    Cross-variable contributions must also work in off-diagonal blocks.

    >>> v.setValue([1., 2., 3.])
    >>> w.setValue([3., 2., 1.])
    >>> eq = ((TransientTerm(var=v) == ExplicitDiffusionTerm(var=w))
    ...       & (TransientTerm(var=w) == ExplicitDiffusionTerm(var=v)))
    >>> eq.cacheMatrix()
    >>> eq.solve(dt=0.1)
    >>> print(numerix.allclose(v, [0.9, 2., 3.1]))
    True
    >>> print(numerix.allclose(w, [3.1, 2., 0.9]))
    True
    >>> print(numerix.allclose(eq.matrix.numpyArray, 10. * numerix.eye(6)))
    True
    """

    def _buildMatrix(self, var, SparseMatrix, boundaryConditions = (), dt=None, transientGeomCoeff=None, diffusionGeomCoeff=None):
        if hasattr(var, 'old'):
            varOld = var.old
        else:
            varOld = var

        # An offset matrix spans the coupled system, but explicit diffusion
        # only multiplies the values of this variable. Assemble the scalar
        # block without offsets, then return an empty coupled matrix.
        localMatrix = SparseMatrix
        if self._vectorSize(var) == 1:
            localMatrix = getattr(SparseMatrix, "_baseMatrixClass", SparseMatrix)

        varOld, L, b = _AbstractDiffusionTerm._buildMatrix(self, varOld, localMatrix, boundaryConditions = boundaryConditions, dt = dt,
                                                  transientGeomCoeff=transientGeomCoeff, diffusionGeomCoeff=diffusionGeomCoeff)

        return (var, SparseMatrix(mesh=var.mesh), b - L * var.value)

    def _getNormals(self, mesh):
        return mesh._faceCellToCellNormals

    def _treatMeshAsOrthogonal(self, mesh):
        return mesh._isOrthogonal
