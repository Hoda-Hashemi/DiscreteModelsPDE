%forward
h = 1/16;
tau_values = [h, h/2, h/4, h/8, h/16, h/32, h/64];

N = 1/h + 1;

alpha = 0;
beta = 0;

Tf = 5;

xArray = linspace(0,1,N);

a = 1;

d = zeros(1,N)+(2);
c = zeros(1,N)-1;
c = c(1:N-1);
l = zeros(1,N)-1;
l = l(2:N);
AGIJ = [l, d, c];
I = [2:N, 1:N, 1:N-1];
J = [1:N-1, 1:N, 2:N];
AG = sparse(I,J,AGIJ)./h^2;

T = [1, zeros(1, N-2), 1];
IUK = find(T==1);
IUNK = find(T==0);

u_0 = sin(2*pi.*xArray);

figure; % Create a new figure for subplots

for i = 1:length(tau_values)
    tau = tau_values(i);
    M = 5/tau + 1;
    
    B = eye(N-2) - tau.*AG(IUNK,IUNK);
    
    V = zeros(M, N-2);
    V(1,:) = u_0(IUNK);

    % Create a subplot for the current tau
    subplot(2, 4, i); % 2 rows, 4 columns of subplots
    
    for timeStep = 1:M-1
        V(timeStep+1,:) = B*V(timeStep,:).'+(a*tau).*(V(timeStep,:).^2).';
        hold on;
        if mod(timeStep, 10) == 0
            plot(xArray, [0, V(timeStep,:), 0]);
            title(['tau = ', num2str(tau)]);
            pause(0.1);
        end
    end
end