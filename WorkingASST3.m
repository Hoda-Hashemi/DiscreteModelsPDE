tic;
%Discretization domain
L=1;
Tf=5;
L0=0;
t0=0;
%constants and parameters
alpha =1;
beta =2;

epsilon=0.5;
%,1/4,1/2
h=1/8;
%1/8,1/16,1/32

tau = 0.1*h^2;
%number of nodes
nx = (L-L0)/h +1;
nx=floor(nx);
nt = (Tf-t0)/tau +1;
nt=floor(nt);
% Values of x and t
x=L0:h:L;
t=t0:tau:Tf;
%T:
T=zeros(1,nx);
T(1)=1;
T(nx)=1;
%define IUNK,IUK
IUNK = find(T==0);
UNK = find(T==1);
U= zeros(1,nx);
U(1) = alpha;
U(nx)= beta;

v_ = zeros(nt,nx);
for i=1:length(nt)-1
    v_(IUNK)= eps.*(x.^2 + (1 - x.^2).^2) /2;
end

d = (2/h^2*ones(1,nx));
l=((- v /2*h)-(1/h^2));
l = l(2:nx);
c= ((v /2*h) -(1/h^2));
c = c(1:nx-1);
%Getting the matrix Euler forward
[I,J,AGIJ] = TableofCoeff(d,l,c);

EF = sparse(I, J, AGIJ);
%solution matrix filling the BC, first row
M=zeros(nt,nx);
u_initial   = alpha +(beta-alpha).* x +sin(2* pi.*x);   
M(1,:)=u_initial;
M(:,1)=alpha;
M(:,nx)=beta;

U(UNK)=u_initial(UNK);
U(IUNK)=u_initial(IUNK);

B=(eye(length(IUNK),length(IUNK))-tau*EF(IUNK,IUNK)); %Forward
%B=(eye(length(IUNK),length(IUNK))+tau*EF(IUNK,IUNK)); %Backward

for t_index= 1:length(t)-1

    ux  = beta-alpha +2*pi* exp(-t(t_index)) .*cos(2*pi.*x) ;

    uxx = -4*pi^2*exp(-t(t_index)) .*sin(2*pi.*x);

    ut  = -exp(-t(t_index)) .*sin(2*pi.*x);

    f=ut - uxx + v .* ux;

    M(t_index+1,IUNK) =  M(t_index,IUNK)*B - tau .* (EF(IUNK,UNK)*U(UNK).').' + tau.*f(IUNK); %Forward
    %M(t_index,IUNK) =  B \ (M(t_index-1,IUNK) - tau .* (EF(IUNK,UNK)* U(UNK).').' +tau.*f(IUNK)).'; %Backward
end

% t = toc;
% elapsedTime = [elapsedTime, t];

% Display the elapsed time
% disp(['Elapsed time: ' num2str(elapsedTime) ' seconds'])


