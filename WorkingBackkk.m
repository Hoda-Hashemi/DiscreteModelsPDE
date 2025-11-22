%backward
h = 1/32;
tau = 0.1*h^2;

epsilon = 1/2;
N = 1/h + 1;
M = 5/tau +1;


alpha = 1;
beta = 2;

Tf = 5;

xArray = linspace(0,1,N);
tArray = linspace(0,Tf, M);

[X, T] = meshgrid(xArray, tArray);

u = alpha + (beta - alpha).*X+exp(-T).*sin((2*pi).*X);
ux = (beta-alpha)+2*pi*exp(-T).*cos(2*pi.*X);
ut = -exp(-T).*sin(2*pi.*X);
uxx = -4*pi^2*exp(-T).*sin(2*pi.*X);
v = epsilon.*(X.^2+(1-X).^2)./2;

f = ut-uxx+v.*ux;

d = zeros(1,N)+(2)/(h^2);
c = -1/h^2 + v(1,:)./(2*h);
c = c(1:N-1);
l = -1/h^2 - v(1,:)./(2*h);
l = l(2:N);
AGIJ = [l, d, c];
I = [2:N, 1:N, 1:N-1];
J = [1:N-1, 1:N, 2:N];
AG = sparse(I,J,AGIJ);

T = [1, zeros(1, N-2), 1];
IUK = find(T==1);
IUNK = find(T==0);

B = eye(N-2)+tau.*AG(IUNK,IUNK);
    
Z = AG(IUNK,IUK)*[alpha;beta];

V = zeros(M,N-2);
V(1,:) = u(1,IUNK);

for timeStep = 2:M
    V(timeStep,:) = B\(V(timeStep-1,:)+tau.*f(timeStep-1,IUNK)-tau.*Z.').'; %backward
    % hold on;
    % scatter(xArray, [alpha, V(timeStep,:),beta]);
    % pause(0.1);
end
alphas = zeros(M,1)+ alpha;
betas = zeros(M,1)+ beta;
V = [alphas, V, betas];

plotU=[];
important_times = [0.5,1,2,3,4,5];
for t= important_times
    t_index = t/tau +1;
    plotU=[plotU;V(t_index,:)];
end


