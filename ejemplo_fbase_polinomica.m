%EJEMPLO FUNCION BASE POLINOMICO+A
clc
clear all
g = @(x) sin(x).^4; %función objetivo
x0 = 2:2:16;
Grado = 7;
X = zeros(length(x0),Grado+1);
for n=0:Grado
    X(:,1+n) = (x0').^n;
end 
y =[g(x0)]'; %conjunto de evaluaciones
theta = mod_lin(X,y)
y_aprox = @(x) 0; 
for n = 0:Grado
    y_aprox = @(x) y_aprox(x) + theta(n+1) * x.^n;
end
y_aprox
figure;
fplot(g, [2,16],'b','LineWidth',2);
hold on
plot(X(:,2),y,'ko','MarkerFaceColor','k');
fplot(y_aprox,[2,16],'r--','LineWidth',2);
grid on
legend('Función real','Conjunto evaluaciones','Modelo subrogado', "Fontsize",18)
exportgraphics(gcf, 'funcionbaselineal.png','Resolution',600,'Width',800,'Height',700,Units='pixels');