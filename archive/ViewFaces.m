% visualize_facetypes.m
clear; clc;

% ---------------------------
% Load grid coordinates
% ---------------------------
fid = fopen('square_grid.dat', 'r');
X = {}; Y = {};
xrow = []; yrow = [];

while ~feof(fid)
    line = fgetl(fid);
    if isempty(line)
        if ~isempty(xrow)
            X{end+1} = xrow;
            Y{end+1} = yrow;
            xrow = []; yrow = [];
        end
    else
        vals = sscanf(line, '%f');
        xrow(end+1) = vals(1);
        yrow(end+1) = vals(2);
    end
end
if ~isempty(xrow)
    X{end+1} = xrow;
    Y{end+1} = yrow;
end
fclose(fid);

Nx = numel(X{1}) - 1;
Ny = numel(X) - 1;

% Convert to matrices
Xmat = cell2mat(X');
Ymat = cell2mat(Y');

% ---------------------------
% Load face types
% ---------------------------
facetypes = dlmread('facetypes.dat');

% ---------------------------
% Plot
% ---------------------------
figure; hold on; axis equal;

% Plot grid lines
for j = 1:Ny+1
    plot(X{j}, Y{j}, 'k-', 'LineWidth', 0.5);
end
for i = 1:Nx+1
    xv = cellfun(@(A) A(i), X);
    yv = cellfun(@(A) A(i), Y);
    plot(xv, yv, 'k-', 'LineWidth', 0.5);
end

% Overlay face types (color code)
colormap([0.7 0.7 0.7; ... % 0 interior (gray)
          1.0 0.0 0.0; ... % 1 left (red)
          0.0 0.0 1.0; ... % 2 right (blue)
          0.0 0.8 0.0; ... % 3 bottom (green)
          1.0 0.5 0.0]);   % 4 top (orange)

imagesc([min(Xmat(:)) max(Xmat(:))], [min(Ymat(:)) max(Ymat(:))], facetypes');
set(gca,'YDir','normal');
alpha(0.3);  % make transparent
caxis([0 4]);
title('Grid Face Types');
xlabel('x'); ylabel('y');
