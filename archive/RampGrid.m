clear; clc; close all;

%% === Read grid lines (same as your code) ===
filename = 'flatplate_grid.dat';
fid = fopen(filename, 'r');
if fid < 0
    error('Could not open %s', filename);
end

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

%% === Plot grid ===
figure; hold on; axis equal;
for j = 1:numel(X)
    plot(X{j}, Y{j}, 'k-');
end
for i = 1:numel(X{1})
    xv = cellfun(@(A) A(i), X);
    yv = cellfun(@(A) A(i), Y);
    plot(xv, yv, 'k-');
end

xlabel('x'); ylabel('y');
title('Ramp Grid Visualization');

%% === Overlay cell centers ===
cellfile = 'flatplate.dat';
if isfile(cellfile)
    data = readmatrix(cellfile);
    xc = data(:,1);
    yc = data(:,2);
    vol = data(:,3);
    scatter(xc, yc, 25, 'r', 'filled');
else
    warning('Could not find %s', cellfile);
end

%% === Overlay face normals ===
% Expecting: x_face, y_face, nx, ny, area
facefile = 'faces.dat'; % or merge into single face file
if isfile(facefile)
    facedata = readmatrix(facefile);
    xf = facedata(:,3);
    yf = facedata(:,4);
    nx = facedata(:,5);
    ny = facedata(:,6);

    % Scale normal length for visualization
    L = 0.005; % adjust to taste
    quiver(xf, yf, L*nx, L*ny, 0, 'b', 'LineWidth', 1);
else
    warning('Could not find %s', facefile);
end

legend({'Grid lines','Cell centers','Face normals'});

%% === Read solution (U) and overlay density ===
ufile = 'U_init.dat';   % whatever name your Fortran code wrote

if isfile(ufile)
    Udata = readmatrix(ufile);

    % Columns:
    % col1 = var_index (ignored)
    % col2 = cell_index
    % col3 = rho
    % col4 = rho*u
    % col5 = rho*v
    % col6 = E

    cell_idx = Udata(:,2);
    rho      = Udata(:,3);
    Nx = i-1; Ny=j-1;

    % Your cell centers already loaded as xc, yc
    if exist('xc','var') && length(rho)==length(xc)
        % Density scatter plot overlay
        figure; hold on; axis equal;
        
        % Plot grid again
        for j = 1:numel(X)
            plot(X{j}, Y{j}, 'k-');
        end
        for i = 1:numel(X{1})
            xv = cellfun(@(A) A(i), X);
            yv = cellfun(@(A) A(i), Y);
            plot(xv, yv, 'k-');
        end

        % Reshape cell centers and density into 2D fields
        XC  = reshape(xc,  Nx, Ny).';   % size = Ny x Nx
        YC  = reshape(yc,  Nx, Ny).';
        RHO = reshape(rho, Nx, Ny).';
        
        % Now plot contour
        contourf(XC, YC, RHO, 1, 'LineStyle', 'none');
        colorbar;
        axis equal;
        xlabel('x'); ylabel('y');
        title('Density Field (Initial Condition)');

    else
        warning('Sizes of U and cell-center arrays do not match.');
    end

else
    warning('Solution file %s not found.', ufile);
end

