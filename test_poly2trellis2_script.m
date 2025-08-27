% k, n, K, vec
input1 = {3, 4, 5, [36, 14, 32, 07]};
trellis1 = poly2trellis2(input1{:});
spect1 = distspec(trellis1, 5);
fprintf('free dist1: %d\n', spect1.dfree);

%% rate 2/3
inputs_cell_2_3 = {{2, 3, 3, [3, 6, 2]},...
               {2, 3, 4, [17, 06, 15]},...
               {2, 3, 5, [33, 15, 22]},...
               {2, 3, 6, [27, 75, 72]},...
               {2, 3, 7, [177, 055, 112]},...
               {2, 3, 8, [236, 155, 337]}...
               };
cellfun(@(input) distspec(poly2trellis2(input{:})).dfree, inputs_cell_2_3, ...
    'UniformOutput', true)
%% rate 3/7
inputs_cell_3_7 = {{3, 7, 4, [17, 13, 16, 02, 14, 04, 10]},...
                   {3, 7, 5, [06, 24, 15, 13, 26, 34, 37]},...
                   {3, 7, 6, [45, 21, 36, 62, 57, 43, 71]},...
                   {3, 7, 7, [166, 055, 034, 165, 122, 061, 057]},...
                   {3, 7, 8, [245, 216, 334, 045, 124, 216, 357]}
               };
cellfun(@(input) distspec(poly2trellis2(input{:})).dfree, inputs_cell_3_7, ...
    'UniformOutput', true)

%% test poly2trellis_
% https://www.mathworks.com/help/comm/ref/poly2trellis.html
cLen = [5 4];
genMat = [23 35 0; 0 5 13];
trellis_ = poly2trellis_(cLen, genMat)
% trellis.nextStates(1:5,:)

trellis = poly2trellis(cLen, genMat)

N_max = 10;
spect_ = distspec(trellis_, N_max)
spect = distspec(trellis, N_max)

%%
cLen = 3;
genMat = [6 7];
trellis_ = poly2trellis_(cLen, genMat)
trellis = poly2trellis(cLen, genMat)

N_max = 10;
spect_ = distspec(trellis_, N_max)
spect = distspec(trellis, N_max)

trellis_.nextStates
trellis_.outputs
b = [0 1 1 0 1];
c = convenc(b, trellis_)
%% RSC, rate 2/3, from https://ieeexplore.ieee.org/document/669119
trellis1 = poly2trellis([3, 3], [7 0 5; 0 7 6], [7, 7]);  %16 state trellis
% according to the article, it should have 4 states!!
trellis2 = poly2trellis_RSC_Nminus1DivN(3,2, [7, 5, 3]); % 4 state trellis
% rate = 2/3, g(D) = [1, 0, (1 + D^2)/(1 + D + D^2); 0, 1, (1 + D)/(1 + D +
% D^2)];
trellis1.nextStates;
trellis1.outputs;
trellis2.nextStates;
trellis2.outputs;
[trellis1.numStates, trellis2.numStates]


N = 12;
b = randi([0, 1], N,1);
c = convenc2(b, trellis1);
c2 = convenc2(b, trellis2);
% b.'
% c.'
b_resh = reshape(b, 2,[]);
c_resh = reshape(c, 3, []);
c2_resh = reshape(c2, 3, []);
log_vals = b_resh == c_resh(1:2,:);
if all(log_vals(:))
    fprintf('Code IS systematic.\n');
else
    fprintf('Code IS NOT systematic.\n')
end
if all(c == c2)
    fprintf('The two trellises encode b to the THE SAME codeword.\n');
else
    fprintf('The two trellises encode b to a DIFFERENT codeword.\n');
end
% N_max = 10;
% spect = distspec(trellis1, N_max) %catastrophic code
spect = distspec(trellis2, N_max) 
b_aux = [0 1 0 0 1 0 0 1 1 1 1 0];
c_aux = convenc( b2, trellis);
% c_aux_resh = reshape(c2,3,[])

%% RSC, rate 1/2, from https://ieeexplore.ieee.org/document/669119
trellis = poly2trellis(3, [7, 5], 7);
% rate = 1/2, g(D) = [1, (1 + D^2)/(1 + D + D^2)];
trellis.nextStates
trellis.outputs

N = 12;
b = randi([0, 1], N, 1);
c = convenc(b, trellis);
% b.'
% c.'
b_resh = reshape(b, 1,[]);
c_resh = reshape(c, 2, []);
log_vals = b_resh == c_resh(1:1,:);
if all(log_vals(:))
    fprintf('Code IS systematic.\n');
else
    fprintf('Code IS NOT systematic.\n')
end
N_max = 10;
spect = distspec(trellis, N_max) %catastrophic code
b2 = [0 1 0 0 1 0 0 1 1 1 1 0];
c2 = convenc( b2, trellis);
c2_resh = reshape(c2,3,[])


