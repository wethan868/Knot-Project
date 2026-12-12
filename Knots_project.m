%% testing braid-generated knots and links (success, outputs have been added to a table in project document.)

% unknot
[PD,signs] = TorusKnot(2,1);
J_unknot = JonesPolynomial(PD,signs)

% hopf link
[PD,signs] = TorusKnot(2,2);
J_hopf = JonesPolynomial(PD,signs)

% trefoil
[PD,signs] = TorusKnot(2,3);
J_trefoil = JonesPolynomial(PD,signs)

% alt representation of the trefoil
[PD,signs] = TorusKnot(3,2);
J_trefoil_alt = JonesPolynomial(PD,signs)

% figure-eight
[PD,signs] = WeavingKnot(3,2);
J_figureeight = JonesPolynomial(PD,signs)

% cinquefoil
[PD,signs] = TorusKnot(2,5);
J_cinquefoil = JonesPolynomial(PD,signs)

%% extra tests

% equivalent representations
assert(isAlways(J_trefoil == J_trefoil_alt));
assert(isAlways(J_hopf == J2));

% one-crossing writhe tests
[PD,signs] = BraidToPD(2,1);
assert(FindingWrithe(PD) == 1);

[PD, signs] = BraidToPD(2,-1);
assert(FindingWrithe(PD) == -1);

disp('All consistency and regression tests passed.')

%-----------------------------------------------------------------------------------------

% Planar diagrams - representing knots in a computer 
% Want in the form [  ;   ;   ;   ;   ;   ] with each section a crossing for the
% knot
% each crossing in form i j k l (so the code makes sense)

% Testing knots and links, finding the Jones polynomial and more. 

knot_test = [1 9 2 8; 3 10 4 11; 5 3 6 2; 7 1 8 12; 9 4 10 5; 11 7 12 6];
% example above is the PD representation of the miller institute knot the from knot atlas:
% https://katlas.org/wiki/Planar_Diagrams
Link_test = [1 4 2 3 ; 4 1 3 2 ];
tre = [1 4 2 5; 3 6 4 1; 5 2 6 3];
JonesPolynomial(tre)
w = FindingWrithe(knot_test)
L = FindingLinking(Link_test)
J1 = JonesPolynomial(knot_test)
J2 = JonesPolynomial(Link_test)




%this finds the knot writhe
function writhe = FindingWrithe(knot)
n = size(knot, 1);

% group edges into components (under-strand 1-3, over-strand 2-4)
G = graph([knot(:,1); knot(:,2)], [knot(:,3); knot(:,4)]);
comp = conncomp(G)';  
% finds the connected pieces of the graph, comp(e) is the component number
% of edge label e, so edges with the same number are on the same link
% component. 

writhe = 0;
for i = 1:n
    % below are the two overstrand labels at crossing i
    j = knot(i,2);
    l = knot(i,4);

    members = find(comp == comp(j)); % sorted list of the labels of edges in 
    % the same component as j
    m = numel(members); % number of edges the component has

    if m > 2 % components with more than 2 edges, direction read from label 
        % order
        d = find(members == j) - find(members == l);
        if d == 1 || d == -(m-1)         % l -> j means +1
            writhe = writhe + 1;
        elseif d == -1 || d == m-1       % j -> l means -1
            writhe = writhe - 1;
        else
            error('Crossing %d: invalid cyclic edge numbering.',i);
        end
    else
        % 2-edge component, get its direction from another crossing
        % where it is the under-strand (col 1 -> col 3)
        k = find(comp(knot(:,1)) == comp(j) & (1:n)' ~= i, 1);

        % check the current crossing if no other under-crossing is found
        if isempty(k) && comp(knot(i,1)) == comp(j) && j ~= l
            k = i;
        end

        % pd representation may not contain enough orientation info
        if isempty(k)
            error('Crossing %d: cannot determine orientation from PD notation.', i);
        end

        if knot(k,3) == l                % over-strand goes l -> j
            writhe = writhe + 1;
        else                             % over-strand goes j -> l
            writhe = writhe - 1;
        end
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
function K = KauffmanBracket(pd)
% pd: n-by-4 matrix, one row [a b c d] per crossing
syms A

L = -A^2 - A^-2;  % the value of one closed loop in the Kauffman bracket
n = size(pd, 1);  %the number of crossings
m = max(pd(:));   %the number of arcs
K = 0;

for k = 0:2^n - 1  %2^n possible ways of smoothing, this runs through them all
    s = double(bitget(k, 1:n));   % 0 = A-smoothing, 1 = B-smoothing (a^-1)
    % above bitget reads the binary digits of k, giving a vector of n zeros
    % and 1s. s(i)==0 means A-smoothing of crossing i 
    from = []; %empty lists, each smoothing will add arcs to a graph whose nodes are arc labels
    to = [];
    for i = 1:n         %loops over crossing and reads the four labels of crossing i 
        a = pd(i,1);   
        b = pd(i,2);
        cc = pd(i,3);
        d = pd(i,4);

        if s(i) == 0  %for A smoothing the strands are rejoined as a with b and cc with d
            %this appends the pairs (a,b) and (c,e) to the edge list
            from = [from a cc];
            to = [to b d];
        else   %for B smoothing the strands are rejoined as a with e and b with c so this appends
            % (a,e) and (b,c)
            from = [from a b];
            to = [to d cc];
        end
    end
    % reading below from inside out, first building a graph with m nodes
    % (one per arc label) and an edge between each from(j) and to(j). I had
    % to include the [] so there were no edge weights. Then Conncomp labels
    % each node with the number of its connected group and max is the
    % number of groups which is the same as the number of closed loops.
    loops = max(conncomp(graph(from, to, [], m)));
    nA = sum(s == 0);  % how many crossings got the A and B smoothing
    nB = n - nA;
    K = K + A^(nA - nB) * L^(loops - 1);   %Adds this states contribution. 
end

K = expand(K); % multiplies everything out into a clean polynomial in A

end



function V = JonesPolynomial(PD,signs)
syms A
syms t positive

% compute writhe from pd or use the supplied crossing signs

if nargin < 2
    w = FindingWrithe(PD);
else
    if numel(signs) ~= size(PD,1) || any(~ismember(signs(:),[-1 1]))
        error('Invalid crossing signs.');
    end

    w = sum(signs(:));
end

K = KauffmanBracket(PD);   
f = (-1)^w * A^(-3*w) * K;
V = expand(subs(f, A, t^(-1/4)));

end



function [PD,signs] = BraidToPD(p,word)
% convert the closure of a braid on p strands into pd notation
% word is a vector of signed braid generators
n = length(word);
% check generators are valid
if p<2 || p~=floor(p) || any(word==0) || any(abs(word)>=p) || any(word~=floor(word))
    error('Invalid braid representation.');
end

% check for strands that never participate in a crossing
used = false(1,p);
for g = word
    i = abs(g);
    used(i:i+1)=true;
end

if ~all(used)
    error('Components without crossings arent currently supported')
end

% first, construct the open braid

PD = zeros(n,4);
active = 1:p;
nextLabel = p+1;
successor = zeros(1,p+2*n);
signs = sign(word);

for r = 1:n
    g = word(r);
    i = abs(g);
    % inc. edge labels
    a = active(i);
    b = active(i+1);
    % outc. edge labels
    c = nextLabel;
    d = nextLabel+1;
    % construct crossing in pd notation
    if g>0
        PD(r,:) = [a c d b];
    else
        PD(r,:) = [b a c d];
    end
    % record the orientation along each strand
    successor(a) = d;
    successor(b) = c;
    % update the active edges
    active(i:i+1)=[c d];
    nextLabel = nextLabel + 2;
end

% now close the braid

% identify each final edge with the corresponding initial edge
representative = 1:p+2*n;
representative(active) = 1:p;
PD = representative(PD);
% update the successor relation after closing the braid
closedSuccessor = zeros(1,p+2*n);

for e = find(successor ~= 0)
    u = representative(e);
    v = representative(successor(e));
    closedSuccessor(u) = v;
end

% now need to renumber edges along the oriented components

labels = unique(PD(:));
newLabel = zeros(1,p+2*n);
counter = 1;
for start = labels.'
    if newLabel(start) == 0
        current = start;
        while newLabel(current) == 0
            newLabel(current) = counter;
            counter = counter+1;
            current = closedSuccessor(current);
        end
    end
end

PD = newLabel(PD);

end

% torus knots

function [PD, signs] = TorusKnot(p,q)
word = repmat(1:p-1,1,q);
[PD,signs] = BraidToPD(p,word);

end

% weaving knots

function [PD, signs] = WeavingKnot(p,q)

base = 1:p-1;
base(2:2:end) = -base(2:2:end);
word = repmat(base,1,q);
[PD,signs] = BraidToPD(p,word);

end
    
