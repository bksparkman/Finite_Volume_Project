clear all
close all
clc

grid = readmatrix('ramp_grid.dat');
cells = readmatrix('ramp_gridcc.dat');
faces = readmatrix('faces.dat');

fcx = faces(:,3); fcy = faces(:,4);
nx  = faces(:,5); ny  = faces(:,6);
ft  = faces(:,7);

figure; hold on; axis equal
% Plot grid points
plot(grid(:,1), grid(:,2), 'k.');
% Plot cell centers
plot(cells(:,1), cells(:,2), 'bo');

% Plot face normals
quiver(fcx, fcy, nx*0.05, ny*0.05, 0, 'r');

% Color code by type
colors = ['g','m','c','y'];
for k = 1:max(ft)
    idx = find(ft==k);
    plot(fcx(idx), fcy(idx), [colors(k) 's']);
end

legend('Nodes','Cell Centers','Normals','Type 1','Type 2','Type 3','Type 4')
title('Ramp Grid and Face Normals')
