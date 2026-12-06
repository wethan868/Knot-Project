% Planar diagrams - representing knots in a computer 
% Want in the form [  ;   ;   ;   ;   ;   ] with each section a crossing for the
% knot
% each crossing in form i j k l (so the code makes sense)
knot_test = [1 9 2 8; 3 10 4 11; 5 3 6 2; 7 1 8 12; 9 4 10 5; 11 7 12 6];
Link_test = [1 4 2 3 ; 4 1 3 2 ];

w = FindingWrithe(knot_test)
L = FindingLinking(Link_test)

%this finds the knot writhe
function writhe = FindingWrithe(knot)
n = size(knot, 1);      %crossings 
N = 2 * n;              %edge labels (oriented so must visit each crossing twice)
writhe = 0;
for i = 1:n
    j = knot(i,2);
    l = knot(i,4);
    if mod(j - l, N) == 1        %over-strand goes l to j cyclically
        writhe = writhe + 1;
    elseif mod(l - j, N) == 1    %over-strand goes j to l cyclically
        writhe = writhe - 1;
    end
end
end

function L = FindingLinking(PD)
% PD: planar diagram representation crossings [i j k l]
% Under strand goes i -> k. Positive crossing if over strand goes l -> j.
n = size(PD,1);

% Step 1: label components 
comp = 1:2*n;  
changed = true;
while changed       %repeats until a full pass makes no changes
    changed = false;   
    for r = 1:n         %loops over every crossing r
        for pair = [1 3; 2 4]'
            a = PD(r,pair(1));  b = PD(r,pair(2));  %a and b are the two 
            % edge labels on the same strand at this crossing
            m = min(comp(a), comp(b));  %smaller of the their current component labels
            if comp(a) ~= m || comp(b) ~= m
                %If either label is not already the smaller one, both are
                % set to the smaller label and changed is set to true so
                % the loop runs again. Labels can only decrease so the loop
                % must end. 
                comp(a) = m;  comp(b) = m;  changed = true;
            end
        end
    end
end

% Step 2: sign of each inter-component crossing
total = 0;
for r = 1:n
    i = PD(r,1);  j = PD(r,2);  l = PD(r,4); %An understrand edge and two 
    %two over-strand edges.
    if comp(i) ~= comp(j)
        %Obviously only the crossings between different components matter,
        %i is on the understrand and j is on the overstrand so different
        %labels mean two different components, self-crossings are skipped.
        s = 0; %initialise the sign for the crossing
        %Look at the other crossings where edges j and l appear as under-strand edges.
        %The under strand goes i -> k, so edge e = PD(q,1) ends at crossing q
        % and edge e = PD(q,3) starts there.
        for q = 1:n   %searching all other crossings for the other end of edge
            %of j or edge 1. Each edge appears only twice in the PD code,
            %one of these is crossing r and the other is some crossing q,
            %this is how we find the direction of travel along the
            %over-strand. 
            if q == r, continue; end
            if PD(q,1) == j, s = +1; end   % j leaves r, so l -> j
            if PD(q,3) == j, s = -1; end   % j enters r, so j -> l
            if PD(q,1) == l, s = -1; end   % l leaves r, so j -> l
            if PD(q,3) == l, s = +1; end   % l enters r, so l -> j
        end
        if s == 0 %Just in case none of the four options work, I cannot think
            % of why this would be the case
            error('Crossing %d: cannot determine over-strand direction.', r);
        end
        total = total + s;
    end
end
%divide by 2 for the final linking number.
L = total / 2;
end



%this finds the knot KauffmanBracket 
%thanks Jon
% I assumed below this outputs a row vector of coefficients (including any 
% zero coefficients) and then the
%exponent of the first coefficient, no worries if you do it in another way
%I can just alter my code so it works, just let me know.
function bracket = KauffmanBracket(knot)
end





function Jones = JonesPolynomial(knot)
    [c,e0] = KauffmanBracket(knot);
    % Inputs: c, e0 from bracket function
    w = FindingWrithe(knot);
    c = c*(-1)^w;                  %(-A^3)^(-w) = (-1)^w*A^(-3w)
    Aexp = e0-3*w+(0:numel(c)-1);   %A exponents of f(A)
    tExp = -Aexp/4;                   %A = t^(-1/4) for jones
    [tExp, i] = sort(tExp);
    c = c(i);

    syms t
    V=sum(c.*t.^tExp)  % the Jones polynomial V(t)
end


%braid into a planar diagram?
