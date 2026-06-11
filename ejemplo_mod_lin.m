%EJEMPLO BÁSICO DE MODELO SUBROGADO LINEAL
clc
clear all

%FUNCION LINEAL
f = @(x) 2.*x +3; %función objetivo
Grado=1
x0=2:2:8
for n=0:Grado
    X(:,1+n) = (x0').^n;
end
X
y =[7;11;15;19]; %conjunto de evaluaciones
theta = mod_lin(X,y)
%Ahora calculamos y^
y_aprox = @(x) 0; % Inicializamos en cero
for n = 0:Grado
    y_aprox = @(x) y_aprox(x) + theta(n+1) * x.^n;
end
figure;
fplot(f, [2 8], 'b', 'LineWidth', 2); %funcion objetivo 
hold on;

plot(X(:,2), y, 'ko', 'MarkerFaceColor', 'k'); %conjunto evaluaciones

fplot(y_aprox, [2 8], 'r--', 'LineWidth', 2);
grid on;
legend('Función real','Conjunto evaluaciones','Modelo subrogado', "Fontsize",18)
exportgraphics(gcf, 'funcionlineal.png','Resolution',600,'Width',700,'Height',700,Units='pixels');
