clear; clc; close all;

grid_flag = 2;
% 1 for cylindrical
% 2 for square grid

if grid_flag == 1
    Nx = 20; Ny = 10;
    nodes = readmatrix('cyl.dat');  % size ((Nx+1)*(Ny+1), 2)
elseif grid_flag == 2
    Nx = 10; Ny = 10;
    nodes = readmatrix('square_grid.dat');  % size ((Nx+1)*(Ny+1), 2)
end

nodes(1,3) = 0;
nodes(1,4) = nodes(1,3);

% 1. Read in node coordinates
x_node = reshape(nodes(:,1), Nx+1, Ny+1);  % (i,j) = (row,col)
y_node = reshape(nodes(:,2), Nx+1, Ny+1);

% 2. Plot the grid by connecting lines
figure; hold on; axis equal
% Horizontal lines (constant j)
for j = 1:Ny+1
    plot(x_node(:,j), y_node(:,j), 'k-');  % along i
end
% Vertical lines (constant i)
for i = 1:Nx+1
    plot(x_node(i,:), y_node(i,:), 'k-');  % along j
end

if grid_flag == 1
    % 6. Read and plot I-face normal vectors
    i_faces = readmatrix('cyl_iFace_data.dat');  % i, j, fcx, fcy, S_i, nx, ny
    % 7. Read and plot J-face normal vectors
    j_faces = readmatrix('cyl_jFace_data.dat');  % i, j, fcx, fcy, S_j, nx, ny
    % 3. Read in cell centers
    cells = readmatrix('cyl_cell_data.dat');  % [i, j, xc, yc] or [xc, yc, V]
elseif grid_flag == 2
    % 6. Read and plot I-face normal vectors
    i_faces = readmatrix('square_iFace_data.dat');  % i, j, fcx, fcy, S_i, nx, ny
    % 7. Read and plot J-face normal vectors
    j_faces = readmatrix('square_jFace_data.dat');  % i, j, fcx, fcy, S_j, nx, ny
    % 3. Read in cell centers
    cells = readmatrix('square_grid.dat');  % [i, j, xc, yc] or [xc, yc, V]
end

% Extract columns
fcx_i = i_faces(:,3);
fcy_i = i_faces(:,4);
nx_i = i_faces(:,6);
ny_i = i_faces(:,7);

% Plot on the grid
figure(1);  % reuse grid plot
scale = 0.5;  % adjust for visibility (scale of arrow length)
quiver(fcx_i, fcy_i, nx_i, ny_i, scale, 'b', 'LineWidth', 1.2);

% Extract columns
fcx_j = j_faces(:,3);
fcy_j = j_faces(:,4);
nx_j = j_faces(:,6);
ny_j = j_faces(:,7);

% Plot
quiver(fcx_j, fcy_j, nx_j, ny_j, scale, 'g', 'LineWidth', 1.2);

xc = reshape(cells(:,3), Nx+1, Ny+1);
yc = reshape(cells(:,4), Nx+1, Ny+1);

% 4. Plot cell centers
scatter(xc(:), yc(:), 20, 'filled', 'r');

% 5. OPTIONAL: Read and plot volume contour
V = reshape(cells(:,5), Nx+1, Ny+1);
% pcolor-style plot (plot on cell centers)
figure;
contourf(xc, yc, V, 10);  % transpose for (j,i)
colorbar;
title('Cell Volume Contour');
xlabel('x'); ylabel('y'); axis equal tight;

my_ic = readmatrix('initial_cond.dat');  % xc, yc, f

% Extract columns
f = reshape(my_ic(:, 3), Nx-1, Ny-1);

figure()
contourf(xc, yc, f);
colorbar;
xlabel('x');
ylabel('y');
title('Initial Condition: f(x, y)');
axis equal

my_sol = readmatrix('point_jacobi_sol.dat'); % phi, xc, yc
phi = reshape(my_sol(:, 3), Nx-1, Ny-1);

figure()
contourf(xc, yc, phi);
colorbar;
xlabel('x');
ylabel('y');
title('Residual for Rectangular Grid with Point-Jacobi');
axis equal

% % For Testing
% true_cells = readmatrix('cells.dat');  % [i, j, xc, yc, V]
% true_xc = reshape(true_cells(:,3), Nx, Ny);
% true_yc = reshape(true_cells(:,4), Nx, Ny);
% 
% 
% true_V = reshape(true_cells(:,5), Nx, Ny);
% % pcolor-style plot (plot on cell centers)
% subplot(1,2,2)
% contourf(true_xc, true_yc, true_V, 10);  % transpose for (j,i)
% colorbar;
% title('True Cell Volumes');
% xlabel('x'); ylabel('y'); axis equal tight;



