%forward
tic
h = 1/16;
a = 1;
O1 = [ h  h/2  h/4  h/8  h/16  h/32  h/64 ];
O=h
for tau = O
    N = 1/h + 1;
    M = 5/tau +1;
    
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
    
    B = eye(N-2)-tau.*AG(IUNK,IUNK);
        
    V = zeros(M,N-2);
    % u_0 = -cos(2*pi.*xArray)+1;
    
    u_0 = xArray.*(1 - xArray).*exp(-4.*xArray.*(1-sin(2*pi.*xArray)));
    V(1,:) = u_0(IUNK);
    
    for timeStep = 1:M-1
        V(timeStep+1,:) = B*V(timeStep,:).'+(a*tau).*(V(timeStep,:).^2).';
    end
     elapsedTime = toc;
    disp(['Elapsed time: ' num2str(elapsedTime) ' seconds'])  
end
