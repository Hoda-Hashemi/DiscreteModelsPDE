tic

h= 1/4;

L=1;
N=L/h +1;
x=0:h:L;
u =(1+x).*sin(x);
a= 1+x.^2;
b = sin(x).^2;
v= 10^-2 * x.^2;
U = zeros(N,1);
U(N) = (1+ L) * sin(L);
T = zeros(N,1);
T(1) = 1;
T(N) = 1;
f= -a.*(2*cos(x) -(1+x).*sin(x))+v.*(sin(x)+(1+x).*cos(x))+b.*((1+x).*sin(x));

d = (2/(h^2))*a +b;
c= -a /h^2+ v./(2*h);
c = c(1:N-1);
l= (-1/(h^2))*a - (1/(2*h))*v;
l = l(2:N);

[I,J,AGIJ] = TableofCoeff(d,l,c); 

AG = sparse(I,J,AGIJ);
IUNK = find(T==0);
IUK = find(T==1);
A= AG(IUNK,IUNK);

F= f(IUNK)- (AG(IUNK, IUK)* U(IUK)).';
U(IUNK)=A\F.';
%plot(x,U,'.r',x,(1+x).*sin(x),'b');

cond(A);
max1= max(abs(u.' - U));
max2= max(abs(u.' - U)) ./ h^2;
elapsedTime = toc;

% Display the elapsed time
disp(['Elapsed time: ' num2str(elapsedTime) ' seconds'])

x1= 0:1/10:1;
x2= 0:1/16:1;
x3 =0:1/20:1;
u1= [0 0.1098  0.2384 0.3842 0.5452 0.7191 0.9034 1.0952 1.2912 1.4883  1.6829];
u2=[0    0.0664    0.1403    0.2214    0.3093    0.4035    0.5036    0.6090    0.7191    0.8333 0.9508    1.0709    1.1929    1.3159    1.4391    1.5618    1.6829];
u3 = [0    0.0525    0.1098    0.1719    0.2384    0.3093    0.3842    0.4629    0.5452    0.6307 0.7191    0.8102    0.9034    0.9986    1.0952    1.1929    1.2912    1.3899    1.4883    1.5862 1.6829];

U1=[0    0.1097    0.2382    0.3839    0.5449    0.7189    0.9032    1.0950    1.2911    1.4882 1.6829];
U2=[0    0.0663    0.1402    0.2213    0.3092    0.4034    0.5035    0.6089    0.7190    0.8332 0.9507    1.0708    1.1928    1.3158    1.4391    1.5618    1.6829];
U3=[0    0.0525    0.1098    0.1718    0.2384    0.3092    0.3841    0.4628    0.5451    0.6306 0.7191    0.8101    0.9034    0.9985    1.0951    1.1928    1.2912    1.3898    1.4883    1.5862 1.6829];


hold on
plot(x1,U1,'r' );

plot(x2,U2, 'g');
plot(x3,U3, 'c');

plot(x3,u3, 'b');

legend('prediction solution U vs x when h=1/10', 'h=1/16', 'h=1/20', 'solution u vs x for h=1/20')
xlabel('x')
ylabel('u,U')
title('Plotting the graph when h=1/10, 1/16, 1/20')
hold off


hs=[1/4 1/8 1/10 1/16 1/20];
hh=[-log(4) -log(8) -log(10) -log(16) -log(20)];
errors = [0.0017 4.2986e-04 2.7630e-04 1.0881e-04 6.9634e-05];
logerrors = [log(0.0017) log(4.2986e-04) log(2.7630e-04) log(1.0881e-04) log(6.9634e-05)];

 
con2=polyfit(hh,logerrors,1);

fit=polyval(con2,hh);
plot(hh,fit ,'r', hh,logerrors, '.b');
legend('polyfit','data')





