function I = interpolCentersToNodes1D(k, m)
% interpolation operator from staggered centers to nodes
% m is the number of cells in the logical x-axis
% nodal logical coordinates are [0:1:m]
% centers logical coordinates [0,0.5:m-0.5,m]

    I = interpolCentersToFacesD1D(k, m);
end