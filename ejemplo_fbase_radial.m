%EJEMPLO FUNCION BASE RADIAL 
clc
clear all
f = @(x) sin(x).^4; %Funcion objetivo
x0 = [2;4;6;8;10;12;14;16]; %conjunto muestral
sigma = 0.9;
tipo = 'multicuadratica';
n = length(x0);
X = zeros(n,n);
 for j = 1:n
     X(:,j) = base_radial(x0,x0(j),sigma, tipo);
 end
 X
y0 = [f(x0)] %conjunto de evaluaciones
theta = mod_lin(X,y0)
y_aprox = @(x) 0;
for i = 1:n
    y_aprox= @(x) y_aprox(x) + theta(i) * base_radial(x,x0(i),sigma,tipo);
end
figure;
fplot(f, [2, 16], 'b', 'LineWidth', 2); hold on;
fplot(y_aprox, [2, 16], 'r--', 'LineWidth', 2);
plot(x0, y0, 'ko', 'MarkerFaceColor', 'k');
grid on;
legend('Función real','Conjunto evaluaciones','Modelo subrogado', "Fontsize",16)
exportgraphics(gcf, 'funcionbaseradial.png','Resolution',600,'Width',800,'Height',700,Units='pixels');