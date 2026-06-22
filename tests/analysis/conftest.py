"""Local pytest config for the analysis test subtree.

Vendored analysis tests import via absolute package paths and a tests-local
``fixtures`` module imported as ``tests.analysis.fixtures``. No sys.path
injection is needed; this file anchors the directory as a test package.
"""
