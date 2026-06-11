%% EXPERIMENTO 3: EXTENDER LA FUNCION A R^N
clc
clear all

% 1. Definición de la función objetivo real 
f = @(X_vars) (X_vars(:,1)-2).^2 + (X_vars(:,2)-2).^2 + sin(4*X_vars(:,1)) + sin(4*X_vars(:,2));
x_lo = 0; x_hi = 4;
y_lo = 0; y_hi = 4;
L = x_hi - x_lo;

% Calcular el mínimo global real exacto
options_opt = optimset('TolX', 1e-9, 'TolFun', 1e-9);
[x_opt_real, f_opt_real] = fminsearch(f, [2, 2], options_opt);

fprintf('--- SOLUCIÓN EXACTA REAL DE REFERENCIA (2D) ---\n');
fprintf('Punto óptimo (x*, y*) real = (%.6f, %.6f)\n', x_opt_real(1), x_opt_real(2));
fprintf('f(x*, y*) real = %.6f\n\n', f_opt_real);

%% PARÁMETROS FIJOS
k = 6; % 6 puntos por eje
s = k * k; % 36 puntos en total
M = 6; % 6 funciones base para todos

% Malla de muestreo
[X_mesh, Y_mesh] = meshgrid(linspace(x_lo, x_hi, k), linspace(y_lo, y_hi, k));
x_sample = [X_mesh(:), Y_mesh(:)]; 
y_sample = f(x_sample);

%% 1. AJUSTE Y OPTIMIZACIÓN DE FUNCION BASE POLINÓMICA 2D
X_design_poly = [ones(s,1), x_sample(:,1), x_sample(:,2), x_sample(:,1).^2, x_sample(:,2).^2, x_sample(:,1).*x_sample(:,2)];
theta_poly = mod_lin(X_design_poly, y_sample);

f_sub_poly = @(xy) theta_poly(1) + theta_poly(2)*xy(:,1) + theta_poly(3)*xy(:,2) ...
                 + theta_poly(4)*xy(:,1).^2 + theta_poly(5)*xy(:,2).^2 + theta_poly(6)*xy(:,1).*xy(:,2);

[x_opt_poly, ~] = fminsearch(f_sub_poly, [2, 2], options_opt);
f_real_en_poly = f(x_opt_poly);
err_poly = abs((f_real_en_poly - f_opt_real) / f_opt_real);
%% 2. AJUSTE Y OPTIMIZACIÓN DE FUNCION BASE TRIGONOMÉTRICA 2D
X_design_trig = zeros(s, M);
X_design_trig(:, 1) = 0.5;
arg_x = (2 * pi * 1 * (x_sample(:,1) - x_lo)) / L;
arg_y = (2 * pi * 1 * (x_sample(:,2) - y_lo)) / L;
X_design_trig(:, 2) = sin(arg_x);
X_design_trig(:, 3) = cos(arg_x);
X_design_trig(:, 4) = sin(arg_y);
X_design_trig(:, 5) = cos(arg_y);
X_design_trig(:, 6) = sin(arg_x + arg_y); 

theta_trig = mod_lin(X_design_trig, y_sample);
f_sub_trig = @(xy) evaluar_trig_2d(xy, theta_trig, x_lo, y_lo, L);

[x_opt_trig, ~] = fminsearch(f_sub_trig, [2, 2], options_opt);
f_real_en_trig = f(x_opt_trig);
err_trig = abs((f_real_en_trig - f_opt_real) / f_opt_real);
%% 3. AJUSTE Y OPTIMIZACIÓN DE BASE RADIAL (RBF) 2D - CORREGIDO
centros = [
    0.5, 0.5;
    1.0, 3.5;
    2.0, 2.0;
    3.5, 1.0;
    3.5, 3.5;
    2.0, 3.8
];

sigma = 2.0; 
tipo_rbf = 'gaussiana';

X_design_rbf = zeros(s, M);
for j = 1:M
    X_design_rbf(:, j) = base_radial(x_sample, centros(j, :), sigma, tipo_rbf);
end
theta_rbf = mod_lin(X_design_rbf, y_sample);
f_sub_rbf = @(xy) evaluar_rbf_2d(xy, theta_rbf, centros, sigma, tipo_rbf);

[x_opt_rbf, ~] = fminsearch(f_sub_rbf, [2, 2], options_opt);
f_real_en_rbf = f(x_opt_rbf);
err_rbf = abs((f_real_en_rbf - f_opt_real) / f_opt_real);
%% IMPRESIÓN DE RESULTADOS POR CONSOLA
%% IMPRESIÓN DE RESULTADOS POR CONSOLA (ACTUALIZADO)
fprintf('--- COMPARATIVA DE ERRORES RELATIVOS EN EL MÍNIMO 2D (BASADO EN IMÁGENES) ---\n');
fprintf('%-18s %-22s %-16s %-15s\n', 'Tipo de Base', 'Coordenadas (x*, y*)', 'f_sub(x*, y*)', 'Error Relativo');
fprintf('%-18s (%.5f, %.5f)       %-16.6f %-15.6e\n', 'Polinómica', x_opt_poly(1), x_opt_poly(2), f_sub_poly(x_opt_poly), err_poly);
fprintf('%-18s (%.5f, %.5f)       %-16.6f %-15.6e\n', 'Trigonométrica', x_opt_trig(1), x_opt_trig(2), f_sub_trig(x_opt_trig), err_trig);
fprintf('%-18s (%.5f, %.5f)       %-16.6f %-15.6e\n', 'Base Radial (RBF)', x_opt_rbf(1), x_opt_rbf(2), f_sub_rbf(x_opt_rbf), err_rbf);

%% GENERACIÓN DE MALLA DENSA PARA GRÁFICAS 3D
[X_plot, Y_plot] = meshgrid(linspace(x_lo, x_hi, 100), linspace(y_lo, y_hi, 100));
xy_plot_vector = [X_plot(:), Y_plot(:)];

Z_real = reshape(f(xy_plot_vector), size(X_plot));
Z_poly = reshape(f_sub_poly(xy_plot_vector), size(X_plot));
Z_trig = reshape(f_sub_trig(xy_plot_vector), size(X_plot));
Z_rbf  = reshape(f_sub_rbf(xy_plot_vector), size(X_plot));

% FIGURA 1: FUNCIÓN REAL
figure(1);
surfc(X_plot, Y_plot, Z_real, 'EdgeColor', 'none'); hold on;
plot3(x_sample(:,1), x_sample(:,2), y_sample, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
plot3(x_opt_real(1), x_opt_real(2), f_opt_real, 'm*', 'MarkerSize', 12, 'LineWidth', 3);
title('Función Objetivo Real 2D',"FontSize",16); xlabel('X',"FontSize",16); ylabel('Y',"FontSize",16); zlabel('f(X,Y)',"FontSize",16);
colorbar; colormap('jet'); grid on; hold off;
exportgraphics(gcf, 'exp3_real.png','Resolution',600,'Width',800,'Height',700,Units='pixels');


% FIGURA 2: SUBROGADO POLINÓMICO
figure(2);
surfc(X_plot, Y_plot, Z_poly, 'EdgeColor', 'none'); hold on;
plot3(x_sample(:,1), x_sample(:,2), y_sample, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
plot3(x_opt_poly(1), x_opt_poly(2), f_sub_poly(x_opt_poly), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 10);
title('Modelo Subrogado Polinómico 2D',"FontSize",16); xlabel('X',"FontSize",16); ylabel('Y',"FontSize",16); zlabel('f\_poly(X,Y)',"FontSize",16);
colorbar; colormap('jet'); grid on; hold off;
exportgraphics(gcf, 'exp3_pol.png','Resolution',600,'Width',800,'Height',700,Units='pixels');


% FIGURA 3: SUBROGADO TRIGONOMÉTRICO
figure(3);
surfc(X_plot, Y_plot, Z_trig, 'EdgeColor', 'none'); hold on;
plot3(x_sample(:,1), x_sample(:,2), y_sample, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
plot3(x_opt_trig(1), x_opt_trig(2), f_sub_trig(x_opt_trig), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 10);
title('Modelo Subrogado Trigonométrico 2D',"FontSize",16); xlabel('X',"FontSize",16); ylabel('Y',"FontSize",16); zlabel('f\_trig(X,Y)',"FontSize",16);
colorbar; colormap('jet'); grid on; hold off;
exportgraphics(gcf, 'exp3_trig.png','Resolution',600,'Width',800,'Height',700,Units='pixels');

% FIGURA 4: SUBROGADO RBF (Ahora el óptimo no se irá al infinito)
figure(4);
surfc(X_plot, Y_plot, Z_rbf, 'EdgeColor', 'none'); hold on;
plot3(x_sample(:,1), x_sample(:,2), y_sample, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
plot3(x_opt_rbf(1), x_opt_rbf(2), f_sub_rbf(x_opt_rbf), 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 10);
title('Modelo Subrogado RBF 2D',"FontSize",16); xlabel('X',"FontSize",16); ylabel('Y',"FontSize",16); zlabel('f\_rbf(X,Y)',"FontSize",16);
xlim([x_lo x_hi]); ylim([y_lo y_hi]); 
colorbar; colormap('jet'); grid on; hold off;
exportgraphics(gcf, 'exp3_radial.png','Resolution',600,'Width',800,'Height',700,Units='pixels');


% FIGURA 5: COMPARATIVA DE ERRORES RELATIVOS CORREGIDA (Escala Lineal Estándar)
figure(5);
errores = [err_poly, err_trig, err_rbf];
nombres_bases = {'Polinómica', 'Trigonométrica', 'RBF'};
bar(errores, 0.6, 'FaceColor', [0.5 0.2 0.6]); 
set(gca, 'XTickLabel', nombres_bases);
title('Experimento 3: Error Relativo ',"FontSize",16);
ylabel('Error Relativo',"FontSize",16); 
grid on;
exportgraphics(gcf, 'exp3_errores.png','Resolution',600,'Width',800,'Height',700,Units='pixels');

ylim([0, max(errores)*1.3]); 

for i = 1:3
    text(i, errores(i) + max(errores)*0.05, sprintf('%.4f', errores(i)), ...
        'HorizontalAlignment', 'center', 'FontWeight', 'bold');
end

%% FUNCIONES AUXILIARES ADAPTADAS A VARIABLES VECTORIALES 2D
function y_val = evaluar_polinomio(x, theta)
    y_val = 0;
    for i = 1:length(theta)
        y_val = y_val + theta(i) .* (x.^(i-1));
    end
end

function y_val = evaluar_trig_2d(xy, theta, x_lo, y_lo, L)
    arg_x = (2 * pi * 1 * (xy(:,1) - x_lo)) / L;
    arg_y = (2 * pi * 1 * (xy(:,2) - y_lo)) / L;
    y_val = theta(1)*0.5 + theta(2)*sin(arg_x) + theta(3)*cos(arg_x) ...
                         + theta(4)*sin(arg_y) + theta(5)*cos(arg_y) + theta(6)*sin(arg_x + arg_y);
end

function y_val = evaluar_rbf_2d(xy, theta, centros, sigma, tipo)
    y_val = 0;
    for i = 1:length(theta)
        phi = base_radial(xy, centros(i,:), sigma, tipo);
        y_val = y_val + theta(i) * phi;
    end
end