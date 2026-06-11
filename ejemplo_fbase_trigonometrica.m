%EJEMPLO FUNCION BASE TRIGONOMÉTRICA CON FUNCION LINEAL
clc
clear all
g = @(x) sin(x).^4; %función objetivo
limite_inferior = 2;
limite_superior = 16;
num_puntos= 8; 
x0 = linspace(limite_inferior,limite_superior,num_puntos);
Grado = 3;
%Longitud del intervalo 
a = min(x0);
b= max(x0);
L=b-a;
%Preparamos la matriz de diseño
X= zeros(length(x0),1+2*Grado);
X(:, 1) = 0.5; %la primera columna es un medio
for i= 1:Grado
    arg= (2* pi* i *(x0'-a))/L; %para que empiece en 0 
    X(:, 2*i) = sin(arg);%columnas pares
    X(:, 2* i+1) = cos(arg); %columnas impares
end 
X
y =[g(x0)]' %conjunto de evaluaciones
theta = mod_lin(X,y) 
y_aprox = @(x) theta(1) * 0.5; % Inicializamos en cero
for i = 1:Grado
    arg= @(x) (2* pi* i *(x-a))./L;
   y_aprox = @(x) y_aprox(x) + theta(2*i) * sin(arg(x)) + theta(2*i+1)*cos(arg(x));
end
y_aprox
figure;
 fplot(g, [2,16],'b','LineWidth',2);
 hold on
 plot(x0,y,'ko','MarkerFaceColor','k');
 fplot(y_aprox,[2,16],'r--','LineWidth',2);
 grid on
 legend('Función real','Conjunto evaluaciones','Modelo subrogado', "Fontsize",18)
 exportgraphics(gcf, 'funcionbasetrig.png','Resolution',600,'Width',800,'Height',700,Units='pixels');