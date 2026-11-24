# Description
Minimal unconstrained 2D Bowyer-Watson Delaunay triangulation. The predicates (in-circle test and orient2d) are not robust against floating point errors.

# Details

The implementation uses Morton code to determine insertion order. This way, consecutive points are spatially close and determining the first bad triangle via walk remains cheap. 

Ghost vertices (and triangles) are used instead of a single "super triangle".

# Usage
Demo application usage:
demo file.txt 

The output is an .obj file. 