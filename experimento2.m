%% EXPERIMENTO 2: COMPARATIVA DE DISTINTAS FUNCIONES BASE CON LAS MISMAS CONDICIONES
clear all
clc

% 1. Definición de la función objetivo real
f = @(x) (x - 3).^2 + 2 * sin(5 * x);
x_lo = 0; 
x_hi = 5;

% Calcular el mínimo global exacto
options_opt = optimset('TolX', 1e-9, 'TolFun', 1e-9);
[x_opt_real, f_opt_real] = fminbnd(f, x_lo, x_hi, options_opt);

fprintf('---SOLUCIÓN EXACTA ---\n');
fprintf('x* real = %.6f\n', x_opt_real);
fprintf('f(x*) real = %.6f\n\n', f_opt_real);

s = 12; % Número de puntos del conjunto muestral
M = 10;  % Número de funciones base /grado

% Puntos equidistantes
x_sample = linspace(x_lo, x_hi, s)';
y_sample = f(x_sample);

x_plot = linspace(x_lo, x_hi, 300);

%% 1. BASE POLINÓMICA (N = 4, para tener 5 funciones)
Grado_poly = M - 1; 
X_poly = zeros(s, Grado_poly + 1);
for j = 0:Grado_poly
    X_poly(:, j+1) = x_sample.^j;
end
theta_poly = mod_lin(X_poly, y_sample);
f_sub_poly = @(x) evaluar_polinomio(x, theta_poly);

%% 2. BASE TRIGONOMÉTRICA (5 términos)
Grado_trig = 2; % 1 + 2*2 = 5 funciones base
X_trig = zeros(s, 1 + 2 * Grado_trig);
X_trig(:, 1) = 0.5; 
L = x_hi - x_lo; % Longitud del intervalo

for i = 1:Grado_trig
    arg = (2 * pi * i * (x_sample - x_lo)) / L; 
    X_trig(:, 2*i)     = sin(arg); % Columnas pares
    X_trig(:, 2*i + 1) = cos(arg); % Columnas impares
end

theta_trig = mod_lin(X_trig, y_sample);
f_sub_trig = @(x) evaluar_trig(x, theta_trig, Grado_trig, x_lo, L);

%% 3. BASE RADIAL (RBF Gaussiana con 5 centros fijos)
centros = linspace(x_lo, x_hi, M); % 5 centros distribuidos
sigma = 1.0;                       % Parámetro de suavidad
tipo_rbf = 'gaussiana';           

X_rbf = zeros(s, M);
for j = 1:M
    X_rbf(:, j) = base_radial(x_sample, centros(j), sigma, tipo_rbf);
end
theta_rbf = mod_lin(X_rbf, y_sample);
f_sub_rbf = @(x) evaluar_rbf(x, theta_rbf, centros, sigma, tipo_rbf);

%% OPTIMIZACIÓN DE LOS TRES MODELOS SUBROGADOS
% Optimizar Polinomio
[x_opt_poly, ~] = fminbnd(f_sub_poly, x_lo, x_hi, options_opt);
err_poly = abs((f(x_opt_poly) - f_opt_real) / f_opt_real);

% Optimizar Trigonométrica
[x_opt_trig, ~] = fminbnd(f_sub_trig, x_lo, x_hi, options_opt);
err_trig = abs((f(x_opt_trig) - f_opt_real) / f_opt_real);

% Optimizar RBF
[x_opt_rbf, ~] = fminbnd(f_sub_rbf, x_lo, x_hi, options_opt);
err_rbf = abs((f(x_opt_rbf) - f_opt_real) / f_opt_real);


%% IMPRESIÓN DE RESULTADOS POR CONSOLA
fprintf('--- COMPARATIVA DE BASES SUBROGADAS (s=%d, M=%d) ---\n', s, M);
fprintf('%-18s %-12s %-12s %-15s\n', 'Tipo de Base', 'x* subrog.', 'f(x* sub) real', 'Error Relativo');
fprintf('%-18s %-12.6f %-12.6f %-15.6e\n', 'Polinómica', x_opt_poly, f(x_opt_poly), err_poly);
fprintf('%-18s %-12.6f %-12.6f %-15.6e\n', 'Trigonométrica', x_opt_trig, f(x_opt_trig), err_trig);
fprintf('%-18s %-12.6f %-12.6f %-15.6e\n', 'Base Radial (RBF)', x_opt_rbf, f(x_opt_rbf), err_rbf);


%% GRÁFICAS 
% FIGURA 1: Comparación de Ajuste Global
figure(1);
plot(x_plot, f(x_plot), 'k--', 'LineWidth', 2); hold on;
plot(x_sample, y_sample, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);

y_poly_plot = arrayfun(f_sub_poly, x_plot);
y_trig_plot = arrayfun(f_sub_trig, x_plot);
y_rbf_plot  = arrayfun(f_sub_rbf, x_plot);

plot(x_plot, y_poly_plot, 'r-', 'LineWidth', 1.5);
plot(x_plot, y_trig_plot, 'g-', 'LineWidth', 1.5);
plot(x_plot, y_rbf_plot, 'b-', 'LineWidth', 1.5);

title('Ajuste de los Modelos Subrogados frente a la Función Real');
xlabel('x'); ylabel('f(x)');
legend('Función Real', 'Puntos Muestreo', 'Subrogado Polinómico', 'Subrogado Trigonométrico', 'Subrogado RBF', 'Location', 'best',"FontSize",16);
grid on; hold off;
exportgraphics(gcf, 'exp2.png','Resolution',600,'Width',800,'Height',700,Units='pixels');


% FIGURA 2: Comparación del Error Relativo en la Optimización
figure(2);
errores = [err_poly, err_trig, err_rbf];
nombres_bases = {'Polinómica', 'Trigonométrica', 'RBF'};
bar(errores, 'FaceColor', [0.2 0.6 0.8]);
set(gca, 'XTickLabel', nombres_bases);
set(gca, 'YScale', 'log'); % Escala logarítmica para apreciar las diferencias gigantescas
title('Error Relativo del Óptimo Encontrado según la Base',"FontSize",18);
ylabel('Error Relativo (Escala Logarítmica)',"FontSize",18);
grid on;
exportgraphics(gcf, 'exp2_error.png','Resolution',600,'Width',800,'Height',700,Units='pixels');

% Añadir el valor numérico exacto encima de cada barra
for i = 1:3
    text(i, errores(i)*1.3, sprintf('%.2e', errores(i)), 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
end


%% FUNCIONES AUXILIARES
function y_val = evaluar_polinomio(x, theta)
    y_val = 0;
    for i = 1:length(theta)
        y_val = y_val + theta(i) .* (x.^(i-1));
    end
end

function y_val = evaluar_trig(x, theta, Grado, a, L)
    y_val = theta(1) * 0.5;
    for i = 1:Grado
        arg = (2 * pi * i * (x - a)) / L;
        y_val = y_val + theta(2*i) * sin(arg) + theta(2*i + 1) * cos(arg);
    end
end

function y_val = evaluar_rbf(x, theta, centros, sigma, tipo)
    y_val = 0;
    for i = 1:length(theta)
        phi = base_radial(x, centros(i), sigma, tipo);
        y_val = y_val + theta(i) * phi;
    end
end