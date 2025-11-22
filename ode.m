global a IUNK A;
h = 1/16;
N = 1/h +1;
tArray = [0, 5];
xArray = linspace(0,1,N);
u_0 = -cos(xArray.*2*pi)+1;
T = [1, zeros(1, N-2), 1];
IUNK = find(T==0);
a = 1;
d = zeros(1,N)-2;
c = zeros(1,N)+1;
c = c(1:N-1);
AGIJ = [c, d, c];
I = [2:N, 1:N, 1:N-1];
J = [1:N-1, 1:N, 2:N];
AG = sparse(I,J,AGIJ);
A = AG(IUNK,IUNK);
[t, u] = ode23(@odefun,tArray,u_0.');
for i = 1:length(u)
    hold on
    if mod(i,2)==0
        plot(xArray, u(i,:))
        pause(0.1)
    end
end
function dydt = odefun(t,y)
    global a IUNK A;
    dydt = [0; A*y(IUNK) - (a.*y(IUNK).^2); 0];
end

% function dydt = odefun(t,y)
%     global IUNK a A;
%     dydt = [0; A*y(IUNK) - (-a.*y(IUNK).^2); 0];
% end