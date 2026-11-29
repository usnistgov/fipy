"""Test numeric implementation of the mesh
"""

__all__ = []

from fipy.tests.doctestPlus import _LateImportDocTestSuite
import fipy.tests.testProgram

def _suite():
    return _LateImportDocTestSuite(docTestModuleNames=(
        'abstractMatplotlibViewer',
        'abstractMatplotlib2DViewer',
        'matplotlib1DViewer',
        'matplotlib2DViewer',
        'matplotlib2DGridViewer',
        'matplotlib2DContourViewer',
        'matplotlib2DGridContourViewer',
        'matplotlibStreamViewer',
        'matplotlibVectorViewer',
        'matplotlibSparseMatrixViewer',
        ), base = __name__)

if __name__ == '__main__':
    fipy.tests.testProgram.main(defaultTest='_suite')
