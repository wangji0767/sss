// Count a row only until its threshold is reached. A budget stop is unknown.
// No 2-hop or k-hop relation is materialized.
struct SparseBalls {
    const CSR& g;
    int k,lb; long long work;
    vector<int> stamp,queue,order;
    Marks active,domain;
    int token=0;
    SparseBalls(const CSR& graph,int kk,int limit,long long budget):
      g(graph),k(kk),lb(limit),work(budget),stamp(g.n),queue(g.n),order(g.n),active(g.n,1),domain(g.n) {
        iota(order.begin(),order.end(),0);
        sort(order.begin(),order.end(),[&](int a,int b){
            return g.deg(a)==g.deg(b)?a<b:g.deg(a)<g.deg(b);
        });
    }
    int ball(int root,const Marks& allowed,int limit){
        if(token==numeric_limits<int>::max()){fill(stamp.begin(),stamp.end(),0);token=0;}
        ++token;stamp[root]=token;
        queue[0]=root;
        int head=0,tail=1;
        for(int h=0;h<k && head<tail;++h){
            int end=tail;
            while(head<end){
                int u=queue[head++];
                if((work-=1+g.deg(u))<0)return -1;
                NEIGH(v,u) if(allowed[v]&&stamp[v]!=token){
                    stamp[v]=token;queue[tail++]=v;
                    if(tail>=limit)return tail;
                }
            }
        }
        return tail;
    }
    // Failed inclusion of root. Each member of an improving club through
    // root must see >lb vertices even inside this smaller induced domain.
    bool fails_local(int root,int n){
        vector<int> members(queue.begin(),queue.begin()+n);
        for(int v:members) domain[v]=1;
        int count=n;
        for(int pass=0;pass<3 && count>lb;++pass){
            int old=count;
            for(int j=n-1;j>=0 && count>lb;--j){
                int v=members[j];
                if(!domain[v])continue;
                int num=ball(v,domain,lb+1);
                if(num<0)break;
                if(num<=lb){
                    domain[v]=0;--count;
                    if(v==root){count=0;break;}
                }
            }
            if(count==old||work<0)break;
        }
        for(int v:members) domain[v]=0;
        return count<=lb;
    }
    void sweep(bool conditional){
        int live=g.n;
        for(int pass=0;pass<10 && work>=0 && live>lb;++pass){
            int old=live;
            for(int u:order)if(active[u]){
                int count=ball(u,active,conditional?min(g.n,4*lb+32)+1:lb+1);
                if(count<0) break;
                if(count<=lb || (conditional && count<=4*lb+32 && fails_local(u,count))){
                    active[u]=0;
                    if(--live<=lb)break;
                }
                if(work<0)break;
            }
            if(old==live)break;
        }
    }
};
int sparse_pass(CSR&g,int k,int lb,long long budget,bool conditional){
    if(g.n<=lb || (conditional && lb>50000))return 0;
    SparseBalls b(g,k,lb,budget);
    b.sweep(conditional);
    int old=g.n;
    if(find(b.active.begin(),b.active.end(),0)!=b.active.end())g.filter(b.active);
    return old-g.n;
}
