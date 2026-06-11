%% EXPERIMENTO 4: ANÁLISIS PARAMÉTRICO DE LA BASE TRIGONOMÉTRICA CON RUIDO
clear all
clc
close all

% 1. Definición de la función objetivo real de Test (Rastrigin 1D)
g = @(x) 10 + x.^2 - 10*cos(2*pi*x);
limite_inferior = -2; 
limite_superior = 2;
L = limite_superior - limite_inferior;

% Calcular el mínimo global exacto de referencia
options_opt = optimset('TolX', 1e-9, 'TolFun', 1e-9);
[x_opt_real, f_opt_real] = fminbnd(g, limite_inferior, limite_superior, options_opt);
fprintf('========================================================================\n');
fprintf('--- SOLUCIÓN EXACTA ORIGINAL DE REFERENCIA (RASTRIGIN) ---\n');
fprintf('x* real = %.6f | f(x*) real = %.6f\n', x_opt_real, f_opt_real);
fprintf('========================================================================\n\n');

% Parámetros del experimento
nivel_ruido = 0.5;
lambda = 1e-4; 
rng(42); 

x_plot = linspace(limite_inferior, limite_superior, 300);

%% =========================================================================
%% ESTUDIO 1: VARIANDO EL GRADO TRIGONOMÉTRICO (s fijo = 15)
%% =========================================================================
s_fijo = 15;
x_sample1 = linspace(limite_inferior, limite_superior, s_fijo)';
y_exacta1 = g(x_sample1);
y_sample1 = y_exacta1 + nivel_ruido * randn(size(y_exacta1)); 
grados = [1, 3, 5, 8, 10]; 

% Grado 1 (3 funciones base)
X_t1 = preparar_matriz_trig(x_sample1, grados(1), limite_inferior, L);
theta1 = noisy_corregida(X_t1, y_sample1, lambda);
f_sub1 = @(x) evaluar_trig(x, theta1, grados(1), limite_inferior, L);

% Grado 3 (7 funciones base)
X_t2 = preparar_matriz_trig(x_sample1, grados(2), limite_inferior, L);
theta2 = noisy_corregida(X_t2, y_sample1, lambda);
f_sub2 = @(x) evaluar_trig(x, theta2, grados(2), limite_inferior, L);

% Grado 5 (11 funciones base)
X_t3 = preparar_matriz_trig(x_sample1, grados(3), limite_inferior, L);
theta3 = noisy_corregida(X_t3, y_sample1, lambda);
f_sub3 = @(x) evaluar_trig(x, theta3, grados(3), limite_inferior, L);

% Grado 8 (17 funciones base)
X_t4 = preparar_matriz_trig(x_sample1, grados(4), limite_inferior, L);
theta4 = noisy_corregida(X_t4, y_sample1, lambda);
f_sub4 = @(x) evaluar_trig(x, theta4, grados(4), limite_inferior, L);

% Grado 10 (21 funciones base)
X_t5 = preparar_matriz_trig(x_sample1, grados(5), limite_inferior, L);
theta5 = noisy_corregida(X_t5, y_sample1, lambda);
f_sub5 = @(x) evaluar_trig(x, theta5, grados(5), limite_inferior, L);

% Optimización e imágenes
[x_opt_g1, ~] = fminbnd(f_sub1, limite_inferior, limite_superior, options_opt);
[x_opt_g2, ~] = fminbnd(f_sub2, limite_inferior, limite_superior, options_opt);
[x_opt_g3, ~] = fminbnd(f_sub3, limite_inferior, limite_superior, options_opt);
[x_opt_g4, ~] = fminbnd(f_sub4, limite_inferior, limite_superior, options_opt);
[x_opt_g5, ~] = fminbnd(f_sub5, limite_inferior, limite_superior, options_opt);

err_g1 = abs((g(x_opt_g1) - f_opt_real) / f_opt_real);
err_g2 = abs((g(x_opt_g2) - f_opt_real) / f_opt_real);
err_g3 = abs((g(x_opt_g3) - f_opt_real) / f_opt_real);
err_g4 = abs((g(x_opt_g4) - f_opt_real) / f_opt_real);
err_g5 = abs((g(x_opt_g5) - f_opt_real) / f_opt_real);

% IMPRESIÓN TABLA ESTUDIO 1
fprintf('--- TABLA ESTUDIO 1: VARIANDO GRADO TRIGONOMÉTRICO (s=15) ---\n');
fprintf('%-12s %-14s %-16s %-15s\n', 'Grado N', 'x* subrog.', 'f_sub(x*)', 'Error Relativo');
fprintf('%-12d %-14.6f %-16.6f %-15.6e\n', grados(1), x_opt_g1, f_sub1(x_opt_g1), err_g1);
fprintf('%-12d %-14.6f %-16.6f %-15.6e\n', grados(2), x_opt_g2, f_sub2(x_opt_g2), err_g2);
fprintf('%-12d %-14.6f %-16.6f %-15.6e\n', grados(3), x_opt_g3, f_sub3(x_opt_g3), err_g3);
fprintf('%-12d %-14.6f %-16.6f %-15.6e\n', grados(4), x_opt_g4, f_sub4(x_opt_g4), err_g4);
fprintf('%-12d %-14.6f %-16.6f %-15.6e\n', grados(5), x_opt_g5, f_sub5(x_opt_g5), err_g5);
fprintf('------------------------------------------------------------------------\n\n');

% FIGURA 1: Ajuste global Estudio 1
figure(1);
plot(x_plot, g(x_plot), 'k--', 'LineWidth', 2); hold on;
plot(x_sample1, y_sample1, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
plot(x_plot, arrayfun(f_sub1, x_plot),  'LineWidth', 1.5);
plot(x_plot, arrayfun(f_sub2, x_plot),  'LineWidth', 1.5);
plot(x_plot, arrayfun(f_sub3, x_plot),  'LineWidth', 1.5);
plot(x_plot, arrayfun(f_sub4, x_plot),  'LineWidth', 1.5);
plot(x_plot, arrayfun(f_sub5, x_plot),  'LineWidth', 1.5);
title('Estudio 1: Variando Grado con Ruido Muestral', 'FontSize', 16);
xlabel('x'); ylabel('g(x)');
set(gca, 'FontSize', 14);
legend('Rastrigin Real', 'Evaluaciones con Ruido', 'Grado = 1', 'Grado = 3', 'Grado = 5','Grado = 8','Grado = 10', 'Location', 'southoutside', 'FontSize', 14);
grid on; hold off;
exportgraphics(gcf, 'exp4_estudio1_ajuste.png','Resolution',600,'Width',800,'Height',700,Units='pixels');

% FIGURA 2: Diagrama de Barras de Errores Estudio 1
figure(2);
errores_g = [err_g1, err_g2, err_g3, err_g4, err_g5];
nombres_g = {'Grado = 1', 'Grado = 3', 'Grado = 5', 'Grado = 8', 'Grado = 10'}; % Corregido vector completo
bar(errores_g, 0.5, 'FaceColor', [0.45 0.25 0.6]);
set(gca, 'XTickLabel', nombres_g);
set(gca, 'YScale', 'log'); 
set(gca, 'FontSize', 14); 
title('Estudio 1: Error Relativo en el Mínimo según el Grado N', 'FontSize', 16);
ylabel('Error Relativo (Escala Logarítmica)', 'FontSize', 14);
grid on;
ylim([min(errores_g)*0.1, max(errores_g)*10]);
for i = 1:5
    text(i, errores_g(i)*1.4, sprintf('%.2e', errores_g(i)), 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 12);
end
exportgraphics(gcf, 'exp4_estudio1_barras.png','Resolution',600,'Width',800,'Height',700,Units='pixels');

%% =========================================================================
%% ESTUDIO 2: VARIANDO EL NÚMERO DE PUNTOS S (Grado fijo = 6)
%% =========================================================================
Grado_fijo = 6;
puntos_s = [6, 10, 20, 50];

% Caso A: s = 6
x_sA = linspace(limite_inferior, limite_superior, puntos_s(1))';
y_sA = g(x_sA) + nivel_ruido * randn(size(x_sA));
X_sA = preparar_matriz_trig(x_sA, Grado_fijo, limite_inferior, L);
theta_sA = noisy_corregida(X_sA, y_sA, lambda);
f_subA = @(x) evaluar_trig(x, theta_sA, Grado_fijo, limite_inferior, L);

% Caso B: s = 10
x_sB = linspace(limite_inferior, limite_superior, puntos_s(2))';
y_sB = g(x_sB) + nivel_ruido * randn(size(x_sB));
X_sB = preparar_matriz_trig(x_sB, Grado_fijo, limite_inferior, L);
theta_sB = noisy_corregida(X_sB, y_sB, lambda);
f_subB = @(x) evaluar_trig(x, theta_sB, Grado_fijo, limite_inferior, L);

% Caso C: s = 20
x_sC = linspace(limite_inferior, limite_superior, puntos_s(3))';
y_sC = g(x_sC) + nivel_ruido * randn(size(x_sC));
X_sC = preparar_matriz_trig(x_sC, Grado_fijo, limite_inferior, L);
theta_sC = noisy_corregida(X_sC, y_sC, lambda);
f_subC = @(x) evaluar_trig(x, theta_sC, Grado_fijo, limite_inferior, L);

% Caso D: s = 50
x_sD = linspace(limite_inferior, limite_superior, puntos_s(4))';
y_sD = g(x_sD) + nivel_ruido * randn(size(x_sD));
X_sD = preparar_matriz_trig(x_sD, Grado_fijo, limite_inferior, L);
theta_sD = noisy_corregida(X_sD, y_sD, lambda);
f_subD = @(x) evaluar_trig(x, theta_sD, Grado_fijo, limite_inferior, L);

% Optimización e errores relativos en la imagen
[x_opt_sA, ~] = fminbnd(f_subA, limite_inferior, limite_superior, options_opt);
[x_opt_sB, ~] = fminbnd(f_subB, limite_inferior, limite_superior, options_opt);
[x_opt_sC, ~] = fminbnd(f_subC, limite_inferior, limite_superior, options_opt);
[x_opt_sD, ~] = fminbnd(f_subD, limite_inferior, limite_superior, options_opt);

err_sA = abs((g(x_opt_sA) - f_opt_real) / f_opt_real);
err_sB = abs((g(x_opt_sB) - f_opt_real) / f_opt_real);
err_sC = abs((g(x_opt_sC) - f_opt_real) / f_opt_real);
err_sD = abs((g(x_opt_sD) - f_opt_real) / f_opt_real);

% IMPRESIÓN TABLA ESTUDIO 2
fprintf('--- TABLA ESTUDIO 2: VARIANDO TAMAÑO MUESTRAL S (Grado=6) ---\n');
fprintf('%-12s %-14s %-16s %-15s\n', 'Puntos s', 'x* subrog.', 'f_sub(x*)', 'Error Relativo');
fprintf('%-12d %-14.6f %-16.6f %-15.6e\n', puntos_s(1), x_opt_sA, f_subA(x_opt_sA), err_sA);
fprintf('%-12d %-14.6f %-16.6f %-15.6e\n', puntos_s(2), x_opt_sB, f_subB(x_opt_sB), err_sB);
fprintf('%-12d %-14.6f %-16.6f %-15.6e\n', puntos_s(3), x_opt_sC, f_subC(x_opt_sC), err_sC);
fprintf('%-12d %-14.6f %-16.6f %-15.6e\n', puntos_s(4), x_opt_sD, f_subD(x_opt_sD), err_sD);
fprintf('========================================================================\n');

% FIGURA 3: Ajuste global Estudio 2
figure(3);
clf;
plot(x_plot, g(x_plot), 'k--', 'LineWidth', 2); hold on;

plot(x_plot, arrayfun(f_subA, x_plot), 'r-', 'LineWidth', 1.5);
plot(x_plot, arrayfun(f_subB, x_plot), 'g-', 'LineWidth', 1.5);
plot(x_plot, arrayfun(f_subC, x_plot), 'b-', 'LineWidth', 1.5);
plot(x_plot, arrayfun(f_subD, x_plot), 'm-', 'LineWidth', 1.5);
title('Estudio 2: Variando Densidad Muestral s con Ruido', 'FontSize', 16);
xlabel('x'); ylabel('g(x)');
set(gca, 'FontSize', 14); 
legend('Rastrigin Real', 'Ajuste s = 6', 'Ajuste s = 10', 'Ajuste s = 20', 'Ajuste s = 50', 'Location', 'southoutside', 'FontSize', 14);
grid on; hold off;
exportgraphics(gcf, 'exp4_estudio2_ajuste.png','Resolution',600,'Width',800,'Height',700,Units='pixels');

% FIGURA 4: Diagrama de Barras de Errores Estudio 2
figure(4);
errores_s = [err_sA, err_sB, err_sC, err_sD];
nombres_s = {'s = 6 nodos', 's = 10 nodos', 's = 20 nodos', 's = 50 nodos'};
bar(errores_s, 0.5, 'FaceColor', [0.2 0.6 0.45]);
set(gca, 'XTickLabel', nombres_s);
set(gca, 'YScale', 'log');
set(gca, 'FontSize', 14); 
title('Estudio 2: Error Relativo en el Mínimo según la Muestra s', 'FontSize', 16);
ylabel('Error Relativo (Escala Logarítmica)', 'FontSize', 14);
grid on;
ylim([min(errores_s)*0.1, max(errores_s)*10]);
for i = 1:4
    text(i, errores_s(i)*1.4, sprintf('%.2e', errores_s(i)), 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 12);
end
exportgraphics(gcf, 'exp4_estudio2_barras.png','Resolution',600,'Width',800,'Height',700,Units='pixels');

%% =========================================================================
%% FUNCIONES AUXILIARES
%% =========================================================================
function X = preparar_matriz_trig(x_vector, Grado, a, L)
    s = length(x_vector);
    X = zeros(s, 1 + 2 * Grado);
    X(:, 1) = 0.5;
    for i = 1:Grado
        arg = (2 * pi * i * (x_vector - a)) / L;
        X(:, 2*i)     = sin(arg);
        X(:, 2*i + 1) = cos(arg);
    end
end

function [theta] = noisy_corregida(X, y, lambda)
    n = size(X,2);
    theta = (X'*X + lambda * eye(n)) \ (X'*y);
end

function y_val = evaluar_trig(x, theta, Grado, a, L)
    y_val = theta(1) * 0.5;
    for i = 1:Grado
        arg = (2 * pi * i * (x - a)) / L;
        y_val = y_val + theta(2*i) * sin(arg) + theta(2*i + 1) * cos(arg);
    end
end