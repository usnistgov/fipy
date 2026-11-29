from fipy.tools import numerix
from fipy.solvers.trilinos.comms.epetraCommWrapper import EpetraCommWrapper

__all__ = ["SerialEpetraCommWrapper"]

class SerialEpetraCommWrapper(EpetraCommWrapper):
    @property
    def procID(self):
        return 0

    @property
    def Nproc(self):
        return 1

    def Norm2(self, vec):
        from fipy.variables.coupledCellVariable import _CoupledCellVariable

        if isinstance(vec, _CoupledCellVariable):
            return numerix.L2norm(vec)

        return numerix.L2norm(numerix.asarray(vec))
