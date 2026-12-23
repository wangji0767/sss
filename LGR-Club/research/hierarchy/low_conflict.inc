    // At maximum conflict degree <= 2 solve the static independent-set
    // relaxation exactly. This never asserts simultaneous paths exist.
    bool sparse_conflicts = false;
    if (method >= 9) {
        int n = F.size()+U.size();
        sparse_conflicts = true;
        for (int i=0;i<U.size();++i)
            if(n-ctx.bitkdn.get_current_size(U[i])>2) {sparse_conflicts=false;break;}
        if(sparse_conflicts) {
            ++blocks;
            vector<unsigned char> seen(U.size());
            vector<int> queue;
            queue.reserve(U.size());
            int cap=F.size();
            for(int i=0;i<U.size();++i) if(!seen[i]) {
                queue.clear();
                queue.push_back(i);
                seen[i]=1;
                bool cycle=true;
                for(int j=0;j<int(queue.size());++j) {
                    int v=U[queue[j]], deg=n-ctx.bitkdn.get_current_size(v);
                    if(deg<2) cycle=false;
                    if(!deg) continue;
                    for(int h=0;h<U.size();++h)
                        if(!seen[h] && !within_k(v,U[h])) {
                            seen[h]=1;
                            queue.push_back(h);
                        }
                }
                cap+=(int(queue.size())+!cycle)/2;
            }
            if(cap<=best_sz) {++cuts; BACK(); return;}
        }
    }
