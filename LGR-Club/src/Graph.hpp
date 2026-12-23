#pragma once
#include <vector>
#include <unordered_set>
#include <string>
#include <fstream>
#include <iostream>
#include <queue>
#include "Timer.hpp"
#include <climits>
#include <cassert>
#include <sstream>  
extern int para_k;
struct Graph {
    int V = 0, E = 0;
    std::vector<std::vector<int>> adj;
    std::vector<std::pair<int, int>> edges;
    std::unordered_set<unsigned long long> edge_hash;
    std::vector<int> core;
    int degeneracy = 0;
    std::vector<int> degeneracy_order;
    Graph() {}
    unsigned long long encode_pairID(unsigned long long v1, unsigned long long v2) const {
        if (v1 > v2) std::swap(v1, v2);
        unsigned long long pairID = ((v1 + v2 + 1) * (v1 + v2) >> 1) + v2;
        return pairID;
    }
    bool is_edge(unsigned long long v1, unsigned long long v2) const {
        return edge_hash.count(encode_pairID(v1, v2));
    }
    void init(int v) {
        V = (v < 0 ? 0 : v);
        E = 0;
        edge_hash.clear();
        adj.resize(V);
        core.clear();
        degeneracy = 0;
        degeneracy_order.resize(V);
        core.resize(V);
    }
    void add_edge(int u, int v) {
        adj[u].push_back(v);
        adj[v].push_back(u);
        edges.push_back({u, v});
        edge_hash.insert(encode_pairID(u, v));
        E++;
    }
    void remove_edge(int u, int v) {
        if (u < 0 || u >= V || v < 0 || v >= V) return;
        unsigned long long pid = encode_pairID(u, v);
        if (!edge_hash.count(pid)) return;
        
         
        auto &au = adj[u];
        for (int i = (int)au.size() - 1; i >= 0; --i) {
            if (au[i] == v) {
                au.erase(au.begin() + i);
                break;
            }
        }
        auto &av = adj[v];
        for (int i = (int)av.size() - 1; i >= 0; --i) {
            if (av[i] == u) {
                av.erase(av.begin() + i);
                break;
            }
        }
        
         
        edge_hash.erase(pid);
        
         
        for (auto it = edges.begin(); it != edges.end(); ++it) {
            if ((it->first == u && it->second == v) || (it->first == v && it->second == u)) {
                edges.erase(it);
                break;
            }
        }
        
        if (E > 0) E--;
    }
    
     
    void remove_vertex_edges(int u) {
        if (u < 0 || u >= V) return;
        
         
        std::vector<int> neighbors = adj[u];
        
        for (int v : neighbors) {
            remove_edge(u, v);
        }
    }
    
     
    void remove_edges(const std::vector<std::pair<int, int>>& edges_to_remove) {
        for (const auto& e : edges_to_remove) {
            remove_edge(e.first, e.second);
        }
    }
    
     
    void clear_edges() {
        for (int i = 0; i < V; ++i) {
            adj[i].clear();
        }
        edges.clear();
        edge_hash.clear();
        E = 0;
    }
    
     
    void remove_invalid_edges() {
        std::vector<std::pair<int, int>> to_remove;
        
        for (const auto& e : edges) {
            int u = e.first, v = e.second;
            if (u < 0 || u >= V || v < 0 || v >= V || u == v) {
                to_remove.push_back(e);
            } else if (!is_edge(u, v)) {
                 
                to_remove.push_back(e);
            }
        }
        
        for (const auto& e : to_remove) {
            remove_edge(e.first, e.second);
        }
    }
    Graph(std::string filename) {
        std::ifstream infile(filename);
        if (!infile.is_open()) {
            throw std::runtime_error("cannot open graph input");
        }

         
        std::string line;
        bool dimacs = false;
        bool header_found = false;
        int declared_edges = 0;
        while (std::getline(infile, line)) {
            if (line.empty()) continue;
            if (line[0] == 'c') continue;
            if (line[0] == 'p') {
                std::stringstream ss(line);
                std::string marker, format, extra;
                if (!(ss >> marker >> format >> V >> declared_edges) || marker != "p" ||
                    format != "edge" || V <= 0 || declared_edges < 0 || (ss >> extra)) {
                    throw std::runtime_error("invalid DIMACS graph header");
                }
                dimacs = true;
                header_found = true;
                break;
            }
             
            std::stringstream ss(line);
            std::string extra;
            if (!(ss >> V >> declared_edges) || V <= 0 || declared_edges < 0 || (ss >> extra)) {
                throw std::runtime_error("invalid plain graph header");
            }
            header_found = true;
            break;
        }
        if (!header_found) throw std::runtime_error("missing graph header");
        
        infile.clear();
        infile.seekg(0, std::ios::beg);

        if (dimacs) {
            init(V);
            int edge_records = 0;
            while (std::getline(infile, line)) {
                if (line.empty() || line[0] == 'c') continue;
                if (line[0] == 'p') continue;  
                if (line[0] == 'e') {
                    int u, v;
                    std::stringstream ss(line);
                    char type;
                    std::string extra;
                    if (!(ss >> type >> u >> v) || type != 'e' || (ss >> extra)) {
                        throw std::runtime_error("invalid DIMACS edge record");
                    }
                    ++edge_records;
                     
                    u--; v--;
                    if (u < 0 || u >= V || v < 0 || v >= V) {
                        throw std::runtime_error("DIMACS vertex ID is out of range");
                    }
                    if (u != v && !is_edge(u, v)) add_edge(u, v);
                } else {
                    throw std::runtime_error("invalid DIMACS graph record");
                }
            }
            if (edge_records != declared_edges) {
                throw std::runtime_error("DIMACS edge count does not match header");
            }
        } else {
             
            int e = 0;
            if (!(infile >> V >> e) || V <= 0 || e != declared_edges) {
                throw std::runtime_error("invalid plain graph header");
            }
            init(V);
            std::vector<std::pair<int,int>> raw;
            raw.reserve((size_t)std::max(0, e));
            int min_idx = INT_MAX, max_idx = -1; bool has_zero = false;
            for (int i = 0; i < e; i++) {
                int u = 0, v = 0;
                if (!(infile >> u >> v)) {
                    throw std::runtime_error("plain graph edge count does not match header");
                }
                raw.push_back({u, v});
                if (u < min_idx) min_idx = u;
                if (v < min_idx) min_idx = v;
                if (u > max_idx) max_idx = u;
                if (v > max_idx) max_idx = v;
                if (u == 0 || v == 0) has_zero = true;
            }
            bool one_based = (!has_zero && min_idx >= 1 && max_idx <= V);
            for (auto &p : raw) {
                int u = p.first;
                int v = p.second;
                if (one_based) { u -= 1; v -= 1; }
                if (!(u >= 0 && u < V && v >= 0 && v < V)) {
                    throw std::runtime_error("plain graph vertex ID is out of range");
                }
                if (u == v) continue;
                if (is_edge(u, v)) continue;
                add_edge(u, v);
            }
            std::string trailing;
            if (infile >> trailing) {
                throw std::runtime_error("plain graph contains records beyond the declared edge count");
            }
        }
        infile.close();
    }
    void ComputeDegeneracy() {
        core.assign(V, 0);
        degeneracy = 0;
        if (V == 0) return;
        std::vector<int> deg(V);
        int Delta = 0;
        for (int i = 0; i < V; i++) { deg[i] = (int)adj[i].size(); if (deg[i] > Delta) Delta = deg[i]; }
        std::vector<int> bin(Delta + 1, 0);
        for (int i = 0; i < V; i++) bin[deg[i]]++;
        int start = 0;
        for (int d = 0; d <= Delta; d++) { int num = bin[d]; bin[d] = start; start += num; }
        std::vector<int> pos(V);
        std::vector<int> vert(V);
        for (int i = 0; i < V; i++) { pos[i] = bin[deg[i]]; degeneracy_order[pos[i]] = i; bin[deg[i]]++; }
        for (int d = Delta; d >= 1; d--) bin[d] = bin[d - 1];
        bin[0] = 0;
        for (int i = 0; i < V; i++) {
            int u = degeneracy_order[i];
            core[u] = deg[u];
            if (core[u] > degeneracy) degeneracy = core[u];
            for (int v : adj[u]) if (deg[v] > deg[u]) {
                int pw = pos[v];
                int pw_new = bin[deg[v]];
                int w = degeneracy_order[pw_new];
                if (v != w) { degeneracy_order[pw_new] = v; degeneracy_order[pw] = w; pos[w] = pw; pos[v] = pw_new; }
                bin[deg[v]]++;
                deg[v]--;
            }
        }
    }
    void ComputeDegeneracy(Timer &timer) {
        core.assign(V, 0);
        degeneracy = 0;
        if (V == 0) return;
        std::vector<int> deg(V);
        int Delta = 0;
        for (int i = 0; i < V; i++) {
            if (timer.elapsed_s() > timer.time_limit_s()) break;
            deg[i] = (int)adj[i].size();
            if (deg[i] > Delta) Delta = deg[i];
        }
        std::vector<int> bin(Delta + 1, 0);
        for (int i = 0; i < V; i++) {
            if (timer.elapsed_s() > timer.time_limit_s()) break;
            bin[deg[i]]++;
        }
        int start = 0;
        for (int d = 0; d <= Delta; d++) {
            if (timer.elapsed_s() > timer.time_limit_s()) break;
            int num = bin[d];
            bin[d] = start;
            start += num;
        }
        std::vector<int> pos(V);
        for (int i = 0; i < V; i++) {
            if (timer.elapsed_s() > timer.time_limit_s()) break;
            pos[i] = bin[deg[i]];
            degeneracy_order[pos[i]] = i;
            bin[deg[i]]++;
        }
        for (int d = Delta; d >= 1; d--) bin[d] = bin[d - 1];
        bin[0] = 0;
        for (int i = 0; i < V; i++) {
            if (timer.elapsed_s() > timer.time_limit_s()) break;
            int u = degeneracy_order[i];    
            core[u] = deg[u];
            if (core[u] > degeneracy) degeneracy = core[u];
            for (int v : adj[u]) {
                if (timer.elapsed_s() > timer.time_limit_s()) break;
                if (deg[v] > deg[u]) {
                    int pw = pos[v];
                    int pw_new = bin[deg[v]];
                    int w = degeneracy_order[pw_new];
                    if (v != w) { degeneracy_order[pw_new] = v; degeneracy_order[pw] = w; pos[w] = pw; pos[v] = pw_new; }
                    bin[deg[v]]++;
                    deg[v]--;
                }
            }
        }
    }
    bool check(std::vector<int> &S) {
        std::vector<char> in(V, 0);
        for (int u : S) in[u] = 1;
        for (int u : S) {
            std::vector<int> dis(V, -1);
            std::queue<int> q;
            dis[u] = 0;
            q.push(u);
            while(!q.empty()) {
                int x = q.front(); q.pop();
                if (dis[x] >= para_k) continue;
                for (int v : adj[x]) {
                    if (!in[v] || dis[v] != -1) continue;
                    dis[v] = dis[x] + 1;
                    if (dis[v] <= para_k) q.push(v);
                }
            }
            for (int v : S) {
                if (dis[v] == -1 || dis[v] > para_k) return false;
            }
        }
        return true;
    }
    std::vector<int> FindDegeneracyOrdering(std::vector<int> &rightdegree) {
        rightdegree.resize(V);
        int Delta = 0;
        for (int i = 0; i < V; i++) {
            rightdegree[i] = (int)adj[i].size();
            if (rightdegree[i] > Delta) Delta = rightdegree[i];
        }
        std::vector<int> bin(Delta + 1, 0);
        for (int i = 0; i < V; i++) bin[rightdegree[i]]++;
        int start = 0;
        for (int d = 0; d <= Delta; d++) {
            int num = bin[d];
            bin[d] = start;
            start += num;
        }
        std::vector<int> pos(V);
        std::vector<int> vert(V);
        for (int i = 0; i < V; i++) {
            pos[i] = bin[rightdegree[i]];
            vert[pos[i]] = i;
            bin[rightdegree[i]]++;
        }
        for (int d = Delta; d >= 1; d--) bin[d] = bin[d - 1];
        bin[0] = 0;
        for (int i = 0; i < V; i++) {
            int minv = vert[i];
            bin[rightdegree[minv]]++;
            for (int j = 0; j < (int)adj[minv].size(); j++) {
                int u = adj[minv][j];
                if (pos[u] > pos[minv]) {
                    if (rightdegree[u] == rightdegree[minv]) {
                        int pw = bin[rightdegree[minv]];
                        int w = vert[pw];
                        if (u != w) {
                            vert[pw] = u;
                            vert[pos[u]] = w;
                            pos[w] = pos[u];
                            pos[u] = pw;
                        }
                        bin[rightdegree[minv] - 1] = pos[minv] + 1;
                        bin[rightdegree[u]]++;
                        rightdegree[u]--;
                    } else {
                        int pw = bin[rightdegree[u]];
                        int w = vert[pw];
                        if (u != w) {
                            vert[pw] = u;
                            vert[pos[u]] = w;
                            pos[w] = pos[u];
                            pos[u] = pw;
                        }
                        bin[rightdegree[u]]++;
                        rightdegree[u]--;
                    }
                }
            }
        }
        return vert;
    }
    std::vector<int> FindDegeneracyOrdering(std::vector<int> &rightdegree, Timer &timer) {
        rightdegree.resize(V);
        int Delta = 0;
        for (int i = 0; i < V; i++) {
            if (timer.elapsed_s() > timer.time_limit_s()) break;
            rightdegree[i] = (int)adj[i].size();
            if (rightdegree[i] > Delta) Delta = rightdegree[i];
        }
        std::vector<int> bin(Delta + 1, 0);
        for (int i = 0; i < V; i++) {
            if (timer.elapsed_s() > timer.time_limit_s()) break;
            bin[rightdegree[i]]++;
        }
        int start = 0;
        for (int d = 0; d <= Delta; d++) {
            if (timer.elapsed_s() > timer.time_limit_s()) break;
            int num = bin[d];
            bin[d] = start;
            start += num;
        }
        std::vector<int> pos(V);
        std::vector<int> vert(V);
        for (int i = 0; i < V; i++) {
            if (timer.elapsed_s() > timer.time_limit_s()) break;
            pos[i] = bin[rightdegree[i]];
            vert[pos[i]] = i;
            bin[rightdegree[i]]++;
        }
        for (int d = Delta; d >= 1; d--) bin[d] = bin[d - 1];
        bin[0] = 0;
        for (int i = 0; i < V; i++) {
            if (timer.elapsed_s() > timer.time_limit_s()) break;
            int minv = vert[i];
            bin[rightdegree[minv]]++;
            for (int j = 0; j < (int)adj[minv].size(); j++) {
                if (timer.elapsed_s() > timer.time_limit_s()) break;
                int u = adj[minv][j];
                if (pos[u] > pos[minv]) {
                    if (rightdegree[u] == rightdegree[minv]) {
                        int pw = bin[rightdegree[minv]];
                        int w = vert[pw];
                        if (u != w) {
                            vert[pw] = u;
                            vert[pos[u]] = w;
                            pos[w] = pos[u];
                            pos[u] = pw;
                        }
                        bin[rightdegree[minv] - 1] = pos[minv] + 1;
                        bin[rightdegree[u]]++;
                        rightdegree[u]--;
                    } else {
                        int pw = bin[rightdegree[u]];
                        int w = vert[pw];
                        if (u != w) {
                            vert[pw] = u;
                            vert[pos[u]] = w;
                            pos[w] = pos[u];
                            pos[u] = pw;
                        }
                        bin[rightdegree[u]]++;
                        rightdegree[u]--;
                    }
                }
            }
        }
        return vert;
    }
    std::vector<int> FindDegeneracyOrdering() {
        std::vector<int> rightdegree;
        return FindDegeneracyOrdering(rightdegree);
    }
    std::vector<int> FindDegeneracyOrdering(Timer &timer) {
        std::vector<int> rightdegree;
        return FindDegeneracyOrdering(rightdegree, timer);
    }
    Graph BuildPowerGraph(int k) const {
        Graph gk; gk.init(V);
        if (k <= 0 || V == 0) return gk;
        if (k == 1) {
            for (auto &e : edges) gk.add_edge(e.first, e.second);
            return gk;
        }
        std::vector<int> dis(V);
        std::vector<int> vis(V, 0);
        std::queue<int> q;
        int token = 0;
        for (int s = 0; s < V; ++s) {
            token++;
            while (!q.empty()) q.pop();
            dis[s] = 0;
            vis[s] = token;
            q.push(s);
            while (!q.empty()) {
                int u = q.front(); q.pop();
                if (dis[u] >= k) continue;
                for (int v : adj[u]) {
                    if (vis[v] == token) continue;
                    dis[v] = dis[u] + 1;
                    vis[v] = token;
                    if (dis[v] <= k) {
                        if (v != s && s < v && !gk.is_edge(s, v)) gk.add_edge(s, v);
                        if (dis[v] < k) q.push(v);
                    }
                }
            }
        }
        return gk;
    }
    Graph BuildPowerGraph(int k, Timer &timer) const {
        Graph gk; gk.init(V);
        if (k <= 0 || V == 0) return gk;
        if (k == 1) {
            for (auto &e : edges) gk.add_edge(e.first, e.second);
            return gk;
        }
        std::vector<int> dis(V);
        std::vector<int> vis(V, 0);
        std::queue<int> q;
        int token = 0;
        for (int s = 0; s < V; ++s) {
            if (timer.elapsed_s() > timer.time_limit_s()) break;
            token++;
            while (!q.empty()) q.pop();
            dis[s] = 0;
            vis[s] = token;
            q.push(s);
            while (!q.empty()) {
                if (timer.elapsed_s() > timer.time_limit_s()) break;
                int u = q.front(); q.pop();
                if (dis[u] >= k) continue;
                for (int v : adj[u]) {
                    if (vis[v] == token) continue;
                    dis[v] = dis[u] + 1;
                    vis[v] = token;
                    if (dis[v] <= k) {
                        if (v != s && s < v && !gk.is_edge(s, v)) gk.add_edge(s, v);
                        if (dis[v] < k) q.push(v);
                    }
                }
            }
        }
        return gk;
    }
};
