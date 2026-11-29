__docformat__ = 'restructuredtext'

__all__ = []

from fipy.terms.faceTerm import FaceTerm
from fipy.variables.meshVariable import MeshVariable
from fipy.variables.faceVariable import FaceVariable
from fipy.variables.cellVariable import CellVariable
from fipy.terms import AbstractBaseClassError
from fipy.terms import VectorCoeffError
from fipy.tools import numerix
from fipy.solvers import INDEX_TYPE

class _AbstractConvectionTerm(FaceTerm):
    """
    .. attention:: This class is abstract. Always create one of its subclasses.
    """
    def __init__(self, coeff=1.0, var=None):
        """
        Create a `_AbstractConvectionTerm` object.

            >>> from fipy import *
            >>> m = Grid1D(nx = 2)
            >>> cv = CellVariable(mesh = m)
            >>> fv = FaceVariable(mesh = m)
            >>> vcv = CellVariable(mesh=m, rank=1)
            >>> vfv = FaceVariable(mesh=m, rank=1)
            >>> __ConvectionTerm(coeff = cv) # doctest: +IGNORE_EXCEPTION_DETAIL
            Traceback (most recent call last):
                ...
            VectorCoeffError: The coefficient must be a vector value.
            >>> __ConvectionTerm(coeff = fv) # doctest: +IGNORE_EXCEPTION_DETAIL
            Traceback (most recent call last):
                ...
            VectorCoeffError: The coefficient must be a vector value.
            >>> __ConvectionTerm(coeff = vcv)
            __ConvectionTerm(coeff=_ArithmeticCellToFaceVariable(value=array([[ 0.,  0.,  0.]]), mesh=UniformGrid1D(dx=1.0, nx=2)))
            >>> __ConvectionTerm(coeff = vfv)
            __ConvectionTerm(coeff=FaceVariable(value=array([[ 0.,  0.,  0.]]), mesh=UniformGrid1D(dx=1.0, nx=2)))
            >>> __ConvectionTerm(coeff = (1,))
            __ConvectionTerm(coeff=(1,))
            >>> ExplicitUpwindConvectionTerm(coeff = (0,)).solve(var=cv, solver=DummySolver()) # doctest: +IGNORE_EXCEPTION_DETAIL
            Traceback (most recent call last):
                ...
            TransientTermError: The equation requires a TransientTerm with explicit convection.
            >>> (TransientTerm(0.) - ExplicitUpwindConvectionTerm(coeff = (0,))).solve(var=cv, solver=DummySolver(), dt=1.)

            >>> (TransientTerm() - ExplicitUpwindConvectionTerm(coeff = 1)).solve(var=cv, solver=DummySolver(), dt=1.) # doctest: +IGNORE_EXCEPTION_DETAIL
            Traceback (most recent call last):
                ...
            VectorCoeffError: The coefficient must be a vector value.
            >>> m2 = Grid2D(nx=2, ny=1)
            >>> cv2 = CellVariable(mesh=m2)
            >>> vcv2 = CellVariable(mesh=m2, rank=1)
            >>> vfv2 = FaceVariable(mesh=m2, rank=1)
            >>> __ConvectionTerm(coeff=vcv2)
            __ConvectionTerm(coeff=_ArithmeticCellToFaceVariable(value=array([[ 0.,  0.,  0.,  0.,  0.,  0.,  0.],
                   [ 0.,  0.,  0.,  0.,  0.,  0.,  0.]]), mesh=UniformGrid2D(dx=1.0, nx=2, dy=1.0, ny=1)))
            >>> __ConvectionTerm(coeff=vfv2)
            __ConvectionTerm(coeff=FaceVariable(value=array([[ 0.,  0.,  0.,  0.,  0.,  0.,  0.],
                   [ 0.,  0.,  0.,  0.,  0.,  0.,  0.]]), mesh=UniformGrid2D(dx=1.0, nx=2, dy=1.0, ny=1)))
            >>> (TransientTerm() - ExplicitUpwindConvectionTerm(coeff = ((0,), (0,)))).solve(var=cv2, solver=DummySolver(), dt=1.)
            >>> (TransientTerm() - ExplicitUpwindConvectionTerm(coeff = (0, 0))).solve(var=cv2, solver=DummySolver(), dt=1.)


        Parameters
        ----------
        coeff : :class:`~fipy.variables.meshVariable.MeshVariable`
            The :class:`~fipy.terms.term.Term`'s coefficient value.
        """
        if self.__class__ is _AbstractConvectionTerm:
            raise AbstractBaseClassError

        self.stencil = None

        if isinstance(coeff, MeshVariable) and coeff.rank < 1:
            raise VectorCoeffError

        if isinstance(coeff, CellVariable):
            coeff = coeff.arithmeticFaceValue

        FaceTerm.__init__(self, coeff=coeff, var=var)

    def _calcGeomCoeff(self, var):
        mesh = var.mesh

        if not isinstance(self.coeff, FaceVariable):
            shape = numerix.array(self.coeff).shape

            if shape != () and shape != (1,) and shape[-1] == 1:
                shape = shape[:-1]

            self.coeff = FaceVariable(mesh=mesh, elementshape=shape, value=self.coeff)

        projectedCoefficients = self.coeff * mesh._orientedAreaProjections

        return projectedCoefficients.sum(0)

    def _getWeight(self, var, transientGeomCoeff=None, diffusionGeomCoeff=None):
        r"""
        Testing that the sign of the equation is taken into account
        when evaluation upwind direction.

        >>> from fipy import Grid1D, CellVariable
        >>> from fipy import (TransientTerm, ConvectionTerm,
        ...                   ImplicitSourceTerm, DiffusionTerm)

        >>> m = Grid1D(nx=3, dx=0.5)
        >>> v = CellVariable(mesh=m)
        >>> v.constrain(1, m.facesLeft)
        >>> v.constrain(0, m.facesRight)

        >>> (-TransientTerm(coeff=1 / m.x) ==
        ...  ConvectionTerm(coeff=[[1]])
        ...  + ImplicitSourceTerm(coeff=m.x)).solve(v, dt=1.)

        >>> v0 = v.copy()
        >>> v[:] = 0
        >>> (TransientTerm(coeff=1 / m.x) ==
        ...  - ConvectionTerm(coeff=[[1]])
        ...  - ImplicitSourceTerm(coeff=m.x)).solve(v, dt=1.)

        >>> print(numerix.allclose(v, v0))
        True

        Test for issue #1223
        Ensure that proportional scaling of diffusion and convection
        coefficients results in the same stencil.

        >>> mesh = Grid1D(nx=20, dx=1.0)
        >>> energy = CellVariable(name="energy", mesh=mesh, value=1.0)
        >>> energy.setValue(3.0, where=mesh.x >= 10.0)
        >>> scale = CellVariable(name="common scale", mesh=mesh, value=1.0)
        >>> diffusion_coefficient = scale.faceValue
        >>> convection_coefficient = (scale * energy).faceGrad

        >>> v = CellVariable(name="solution", mesh=mesh, value=0.0)
        >>> v.constrain(0.0, where=mesh.facesLeft)
        >>> v.constrain(1.0, where=mesh.facesRight)

        >>> eq = (DiffusionTerm(coeff=diffusion_coefficient, var=v)
        ...       - ConvectionTerm(coeff=convection_coefficient, var=v)
        ...       == 0.0)

        >>> eq.solve()

        >>> solution_at_scale_1 = v.value.copy()

        Scale diffusion and convection by same amount and re-solve

        >>> scale.value = 2.0
        >>> v.value = 0.0
        >>> eq.solve()

        >>> solution_at_scale_2 = v.value.copy()

        >>> error = float(max(abs(solution_at_scale_1 - solution_at_scale_2)))
        >>> print(error)
        0.0

        Issue #914: zero diffusion and zero convection must not evaluate
        a zero denominator. The stencil must also remain dependent on
        the face coefficients after construction.

        >>> from fipy import FaceVariable, PowerLawConvectionTerm, serialComm
        >>> mesh = Grid1D(nx=3, communicator=serialComm)
        >>> v = CellVariable(mesh=mesh)
        >>> velocity = FaceVariable(mesh=mesh, rank=1,
        ...                         value=((0., 1., -1., 0.),))
        >>> diffusion = FaceVariable(mesh=mesh, value=(0., 0., 0., 1.))
        >>> term = PowerLawConvectionTerm(velocity)
        >>> alpha = term._getWeight(v, diffusionGeomCoeff=(-diffusion,)
        ...                         )['implicit']['cell 1 diag']
        >>> with numerix.errstate(divide='raise', invalid='raise'):
        ...     print(numerix.allclose(alpha, (0.5, 1., 0., 0.5)))
        True
        >>> velocity.setValue(((0., -1., 1., 0.),))
        >>> with numerix.errstate(divide='raise', invalid='raise'):
        ...     print(numerix.allclose(alpha, (0.5, 0., 1., 0.5)))
        True
        >>> velocity.setValue(((0., -1e-310, 1e-310, 0.),))
        >>> with numerix.errstate(divide='raise', invalid='raise'):
        ...     print(numerix.allclose(alpha, (0.5, 0., 1., 0.5)))
        True
        >>> velocity.setValue(((0., -1., 1., 0.),))
        >>> diffusion.setValue(1.)
        >>> print(numerix.allclose(alpha, (0.5, 0.40951, 0.59049, 0.5)))
        True

        The replacement denominator must retain physical units.

        >>> diffusion = FaceVariable(mesh=mesh, unit="m**2/s",
        ...                          value=(0., 1., 0., 1.))
        >>> velocity = FaceVariable(mesh=mesh, rank=1, unit="m**2/s",
        ...                         value=((0., 1., -1., 0.),))
        >>> term = PowerLawConvectionTerm(velocity)
        >>> alpha = term._getWeight(v, diffusionGeomCoeff=(-diffusion,)
        ...                         )['implicit']['cell 1 diag']
        >>> with numerix.errstate(divide='raise', invalid='raise'):
        ...     print(numerix.allclose(alpha, (0.5, 0.59049, 0., 0.5)))
        True
        """

        if self.stencil is None:

            geomCoeff = self._getGeomCoeff(var)

            geometrySign = 1 - 2 * (geomCoeff < 0)
            diagonalSign = self._getDiagonalSign(transientGeomCoeff,
                                                  diffusionGeomCoeff)
            diagonalSign = 1 - 2 * numerix.all(diagonalSign < 0)
            pecletLarge = 1e+20 * geometrySign * diagonalSign

            if diffusionGeomCoeff is None or diffusionGeomCoeff[0] is None:
                peclet = pecletLarge
            else:
                diffCoeff = diffusionGeomCoeff[0]
                zeroDiffusion = diffCoeff == 0
                # Use a nonzero denominator for zero-diffusion faces.
                # A purely convective face has the upwind limit, whereas
                # a face with neither convection nor diffusion has P = 0.
                unitAsOne = getattr(diffCoeff, "_unitAsOne", 1.)
                peclet = (-geomCoeff * (1 - zeroDiffusion)
                          / (diffCoeff + zeroDiffusion * unitAsOne)
                          + pecletLarge * zeroDiffusion * (geomCoeff != 0))

            alpha = self._alpha(peclet)

            self.stencil = {'implicit' : {'cell 1 diag'    : alpha,
                                          'cell 1 offdiag' : (1-alpha),
                                          'cell 2 diag'    : -(1-alpha),
                                          'cell 2 offdiag' : -alpha}}

        return self.stencil

    def _checkVar(self, var):
        FaceTerm._checkVar(self, var)
        if not (isinstance(self.coeff, FaceVariable) and self.coeff.rank == 1):
            coeffShape = numerix.getShape(self.coeff)
            if (len(coeffShape) == 0) or (coeffShape[0] != var.mesh.dim):
                raise VectorCoeffError

    def _buildMatrix(self, var, SparseMatrix, boundaryConditions=(), dt=None, transientGeomCoeff=None, diffusionGeomCoeff=None):
        """
        A change in diffusion must refresh the boundary-constraint weights.

        >>> import fipy as fp

        >>> mesh = fp.Grid1D(nx=20, dx=1.0)
        >>> diffusion = fp.FaceVariable(mesh=mesh, value=1.)
        >>> convection = fp.FaceVariable(mesh=mesh, rank=1, value=(1.,))
        >>> reused = fp.CellVariable(mesh=mesh, value=0.)
        >>> reused.constrain(0., mesh.facesLeft)
        >>> reused.constrain(1., mesh.facesRight)
        >>> eq = (fp.DiffusionTerm(diffusion, var=reused)
        ...       - fp.ConvectionTerm(convection,
        ...                           var=reused) == 0.)
        >>> eq.solve()

        >>> diffusion.setValue(2.)
        >>> reused.setValue(0.)
        >>> eq.solve()

        >>> rebuilt = fp.CellVariable(mesh=mesh, value=0.)
        >>> rebuilt.constrain(0., mesh.facesLeft)
        >>> rebuilt.constrain(1., mesh.facesRight)
        >>> rebuilt_eq = (fp.DiffusionTerm(diffusion, var=rebuilt)
        ...               - fp.ConvectionTerm(convection,
        ...                                   var=rebuilt) == 0.)
        >>> rebuilt_eq.solve()

        >>> print(numerix.allclose(reused, rebuilt))
        True
        """

        var, L, b = FaceTerm._buildMatrix(self, var, SparseMatrix, boundaryConditions=boundaryConditions, dt=dt, transientGeomCoeff=transientGeomCoeff, diffusionGeomCoeff=diffusionGeomCoeff)

##        if var.rank != 1:

        mesh = var.mesh

        if (not hasattr(self, 'constraintL')) or (not hasattr(self, 'constraintB')):

            weight = self._getWeight(var, transientGeomCoeff, diffusionGeomCoeff)

            if 'implicit' in weight:
                alpha = weight['implicit']['cell 1 diag']
            else:
                alpha = 0.0

            alpha_constraint = (var.faceGrad.constraintMask * 1.0
                                + ~var.faceGrad.constraintMask * alpha)

            def divergence(face_value):
                return (
                    face_value * \
                    (var.faceGrad.constraintMask | var.arithmeticFaceValue.constraintMask) * \
                    self.coeff * mesh.exteriorFaces
                ).divergence * mesh.cellVolumes

            self.constraintL = divergence(alpha_constraint)
            dvar = (var.faceGrad * mesh._cellDistances * mesh.faceNormals).sum(axis=0)
            self.constraintB = divergence(
                (alpha_constraint - 1) * var.arithmeticFaceValue + (alpha - 1)  * dvar * var.faceGrad.constraintMask
            )


        ids = self._reshapeIDs(var, numerix.arange(mesh.numberOfCells,
                                                   dtype=INDEX_TYPE))
        L.addAt(numerix.array(self.constraintL).ravel(), ids.ravel(), ids.swapaxes(0, 1).ravel())
        b += numerix.reshape(self.constraintB.value, ids.shape).sum(0).ravel()

        return (var, L, b)


    def _test(self):
        """Test cases for convection with constraints.

        The following tests both a Dirichlet and a Neumann type
        boundary condition with convection using constraints. It
        checks that the Neumann boundary condition converges without
        multiple iterations of the solve step. The Dirichlet boundary
        condition is second order accurate. The Neumann is only first
        order accurate. These tests were prompted by
        https://github.com/usnistgov/fipy/pull/714.

        >>> import fipy as fp
        >>> import numpy as np

        Test Dirichlet boundary condition with a fixed value on the
        left and a fixed value on the right. Check that the order of
        accuracy is 2.


        >>> nx0 = 64
        >>> mesh = fp.Grid1D(nx=nx0, dx=1. / nx0)
        >>> var = fp.CellVariable(mesh)
        >>> var.constrain(1.0, mesh.facesLeft)
        >>> var.constrain(0.0, mesh.facesRight)
        >>> eqn = fp.CentralDifferenceConvectionTerm((1.0,)) - fp.DiffusionTerm()
        >>> _ = eqn.sweep(var, solver=fp.LinearLUSolver())
        >>> expected =  (np.exp(mesh.x) - np.exp(1.)) / (1 - np.exp(1.))
        >>> error0 = float(np.sqrt(((var.value - expected)**2 * mesh.dx).sum()))

        >>> nx1 = 128
        >>> mesh = fp.Grid1D(nx=nx1, dx=1. / nx1)
        >>> var = fp.CellVariable(mesh)
        >>> var.constrain(1.0, mesh.facesLeft)
        >>> var.constrain(0.0, mesh.facesRight)
        >>> eqn = fp.CentralDifferenceConvectionTerm((1.0,)) - fp.DiffusionTerm()
        >>> _ = eqn.sweep(var, solver=fp.LinearLUSolver())
        >>> expected =  (np.exp(mesh.x) - np.exp(1.)) / (1 - np.exp(1.))
        >>> error1 = float(np.sqrt(((var.value - expected)**2 * mesh.dx).sum()))

        >>> assert np.allclose(np.log(error1 / error0 ) / np.log(nx0 / nx1), 2.0, atol=0.02)

        Test Neumann boundary condition with a fixed value on the left
        and a gradient on the right. Check that the order of accuracy
        is 1.

        >>> dphi = 1.0

        >>> nx0 = 64
        >>> mesh = fp.Grid1D(nx=nx0, dx=1. / nx0)
        >>> var = fp.CellVariable(mesh)
        >>> var.constrain(1.0, mesh.facesLeft)
        >>> _  = var.faceGrad.constrain([dphi], mesh.facesRight),
        >>> eqn = fp.CentralDifferenceConvectionTerm((1.0,)) - fp.DiffusionTerm()
        >>> _ = eqn.sweep(var, solver=fp.LinearLUSolver())
        >>> expected = 1 + dphi * (np.exp(mesh.x) - 1) / np.exp(1.)
        >>> error0 = float(np.sqrt(((var.value - expected)**2 * mesh.dx).sum()))

        >>> nx1 = 128
        >>> mesh = fp.Grid1D(nx=nx1, dx=1. / nx1)
        >>> var = fp.CellVariable(mesh)
        >>> var.constrain(1.0, mesh.facesLeft)
        >>> _ = var.faceGrad.constrain([dphi], mesh.facesRight),
        >>> eqn = fp.CentralDifferenceConvectionTerm((1.0,)) - fp.DiffusionTerm()
        >>> _ = eqn.sweep(var, solver=fp.LinearLUSolver())
        >>> expected = 1 + dphi * (np.exp(mesh.x) - 1) / np.exp(1.)
        >>> error1 = float(np.sqrt(((var.value - expected)**2 * mesh.dx).sum()))

        >>> assert np.allclose(np.log(error1 / error0 ) / np.log(nx0 / nx1), 1.0, atol=0.002)
        """

class __ConvectionTerm(_AbstractConvectionTerm):
    """
    Dummy subclass for tests
    """
    pass

def _test():
    import fipy.tests.doctestPlus
    return fipy.tests.doctestPlus.testmod()

if __name__ == "__main__":
    _test()
