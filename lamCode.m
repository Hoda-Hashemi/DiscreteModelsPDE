h = 1/32;
%1/8,1/16,1/32
tau = 0.1*h^2;

epsilon =1/2;
%0,1/4,1/2

N = 1/h + 1;
M = 5 /tau+1;

xArray = linspace(0,1,N);

beta = 2;
alpha = 1;
t = 0;

u = alpha + (beta - alpha).*xArray+exp(-t)*sin((2*pi).*xArray);
ux = (beta-alpha)+2*pi*exp(-t).*cos(2*pi.*xArray);
ut = -exp(-t).*sin(2*pi.*xArray);
uxx = -4*pi^2*exp(-t).*sin(2*pi.*xArray);
v = epsilon.*(xArray.^2+(1-xArray).^2)./2;

f = ut-uxx+v.*ux;

d = zeros(1,N)+(2)/(h^2);
c = -1/h^2 + v./(2*h);
c = c(1:N-1);
l = -1/h^2 - v./(2*h);
l = l(2:N);
AGIJ = [l, d, c];
I = [2:N, 1:N, 1:N-1];
J = [1:N-1, 1:N, 2:N];
AG = sparse(I,J,AGIJ);

T = [1, zeros(1, N-2), 1];
IUK = find(T==1);
IUNK = find(T==0);

V = zeros(M,N-2);
V(1,:) = u(2:N-1);
% B = eye(N-2)+tau.*AG(IUNK,IUNK); %backward
B = eye(N-2)-tau.*AG(IUNK,IUNK); %forward
alphaArray = zeros(length(V),1)+ alpha;
betaArray = zeros(length(V),1)+ beta;

for timeStep = 2:M %backward
% for timeStep = 1:M-1 % forward
    i = timeStep;
    % Calculate the shading factor (from 0 to 1)
    % shadingFactor = (i - 1) / (M-2);
    % 
    %  % Interpolate between a "whiter" color and bright neon green
    % % Interpolate between faint neon green and bright neon green
    % greenLevel = round(255 * shadingFactor);
    % 
    % % Combine green and a fixed amount of red and blue to get the neon green color
    % hexColor = sprintf('#%02X%02X%02X', 0, greenLevel, 0);
    % 
    % Store the hex color in the cell array

    t = tau*timeStep;
    u = alpha + (beta - alpha).*xArray+exp(-t)*sin((2*pi).*xArray);
    ux = (beta-alpha)+2*pi*exp(-t).*cos(2*pi.*xArray);
    ut = -exp(-t).*sin(2*pi.*xArray);
    uxx = -4*pi^2*exp(-t).*sin(2*pi.*xArray);
    v = epsilon.*(xArray.^2+(1-xArray).^2)./2;
    
    f = ut-uxx+v.*ux;
    
    % hold all
    Z = AG(IUNK,IUK)*[alpha,beta].';
    % V(timeStep,:) = (B\(V(timeStep-1,:).'-tau.*Z));
    V(timeStep,:) = B\(V(timeStep-1,:)+tau.*f(IUNK)-tau.*Z.').'; %backward
    % V(timeStep+1,:) = V(timeStep,:)*B+tau.*f(IUNK)-tau.*Z.'; %forward
    % ylim([0.5 2.5])
    % if mod(timeStep, 10) == 0
    %     scatter(xArray, [alpha, V(timeStep,:), beta],10,'filled', 'MarkerFaceColor', hexColor);
    % end
    % pause(0.0005);
end

V = [alphaArray, V, betaArray];