function I = interpolNodesToCenters1D(k, m)
% interpolation operator from nodal coordinates to staggered centers
% m is the number of cells in the logical x-axis
% nodal logical coordinates are [0:1:m]
% centers logical coordinates [0,0.5:m-0.5,m]

    I = interpolFacesToCentersG1D(k, m);
end