__all__ = []

from fipy.tests.doctestPlus import _LateImportDocTestSuite
import fipy.tests.testProgram

def _suite():
    theSuite = _LateImportDocTestSuite(docTestModuleNames = (
            'dimensions.physicalField',
            'numerix',
            'dump',
            'vector',
            'sharedtempfile',
            'timer',
            'parser'
        ), base = __name__)

    return theSuite

if __name__ == '__main__':
    fipy.tests.testProgram.main(defaultTest='_suite')
