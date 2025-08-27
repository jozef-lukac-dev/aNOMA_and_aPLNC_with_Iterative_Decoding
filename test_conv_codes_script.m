n = 3;
K = 2;
h_vec = [7,3,5];

trellis = poly2trellis_RSC_Nminus1DivN(n,K,h_vec);

% b = [1, 0, 0 ,1, 0, 1, 0 ,1 ,1 ,1, 0, 0, 1, 0,1, 1, 1, 1]';
b = [0     1     0     0     1     0     0     1     1     0     1     0]';
% b = randi([0,1], 20,1);
c = convenc2(b,trellis);
c2 = convenc(b,trellis);
all(c == c2)
reshape(b,2,[])
reshape(c,3,[])

%%
b = randi([0,1],12,1);
%%

nextStates1 = [0,2,1,3;
               3,1,2,0;
               1,3,0,2;
               2,0,3,1];
nextStates2 = [0,1,2,3;
               3,2,1,0;
               1,0,3,2;
               2,3,0,1];
outputsA = [0,3,5,6;
            1,2,4,7;
            0,3,5,6;
            1,2,4,7];
outputsB = [0,5,6,3;
            4,1,2,7;
            0,5,6,3;
            4,1,2,7];

ns = nextStates1;
% ns = nextStates2;

% out = outputsA;
out = outputsB;

trellis2 = struct('numInputSymbols',2^2,...
                  'numOutputSymbols',2^3,...
                  'numStates',4,...
                  'nextStates',ns,...
                  'outputs',out);

distspec(trellis2,10)
