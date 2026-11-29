"""
Test implementation of the viewers
"""

__all__ = []

from fipy.tests.doctestPlus import _LateImportDocTestSuite
import fipy.tests.testProgram

def _suite():
    return _LateImportDocTestSuite(testModuleNames = (
        'vtkViewer.test',
        'matplotlibViewer.test',
        'mayaviViewer.test',
        ),
                                   docTestModuleNames = (
        'tsvViewer',
        'viewerFactoryTest',
        ), base = __name__)

if __name__ == '__main__':
    fipy.tests.testProgram.main(defaultTest='_suite')
