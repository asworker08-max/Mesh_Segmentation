#include "../include/STGraph.h"
#include <queue>


STGraph::STGraph(const DoubleMatrix& AngD, S& A, S& B, S& C) {
	enum { source = -1, terminal = -2 };

	V.push_back(source); V.push_back(terminal);
	V.insert(V.end(), C.begin(), C.end());
	nc = C.size();
	
	for (int i = 0; i < C.size(); i++) {
		int vi = i+2;
		int ci = C[i];
		for (int j = 0; j < A.size(); j++) {
			if (AngD[ci][A[j]] != INF) {
				V.push_back(A[j]);
				int vj = V.size() - 1;
				E.push_back(make_pair(vi, vj));
				E.push_back(make_pair(0, vj));
			}
		}
		for (int j = 0; j < B.size(); j++) {
			if (AngD[ci][B[j]] != INF) {
				V.push_back(B[j]);
				int vj = V.size() - 1;
				E.push_back(make_pair(vi, vj));
				E.push_back(make_pair(1, vj));
			}
		}
		for (int j = 0; j < C.size(); j++) {
			if (AngD[ci][C[j]] != INF && i != j) {
				int vj = j+2;
				E.push_back(make_pair(vi, vj));
			}
		}
	}
	int sum_n = 0;
	double sum_AngD = 0.0;
	for (int i = 0; i < AngD.size(); i++) {
		for (int j = i + 1; j < AngD.size(); j++) {
			if (AngD[i][j] != INF) {
				sum_n++;
				sum_AngD += AngD[i][j];
			}
		}
	}
	double avg_AngD = sum_AngD / sum_n;

	capacity = DoubleMatrix(V.size(), vector<double>(V.size(), INF));
	for (auto e : E) {
		if (e.first == 0 || e.first == 1 || e.second == 0 || e.second == 1) {
			continue;
		}
		capacity[e.first][e.second] = 1.0 / (1.0 + AngD[V[e.first]][V[e.second]] / avg_AngD);
		capacity[e.second][e.first] = capacity[e.first][e.second];
	}

	flow = DoubleMatrix(V.size(), vector<double>(V.size(), 0.0));
	parent = vector<int>(V.size(), -1);
}

//BFS
double STGraph::bfs(int s, int t) {
	fill(parent.begin(), parent.end(), -1);
	parent[s] = -2; // 源点标记为已访问
	queue<pair<int, double>> q;
	q.push({ s, INF }); // (顶点, 当前路径的最小剩余容量)

	while (!q.empty()) {
		int u = q.front().first;
		double current_flow = q.front().second;
		q.pop();

		for (int v = 0; v < V.size(); v++) {
			if (parent[v] == -1 && capacity[u][v] - flow[u][v] > 0) {
				parent[v] = u;
				double new_flow = min(current_flow, capacity[u][v] - flow[u][v]);
				if (v == t) {
					return new_flow; // 到达汇点，返回路径上的最小剩余容量
				}
				q.push({ v, new_flow });
			}
		}
	}
	return -1; // 没有找到增广路径
}

//最大流
double STGraph::maxFlow(int s, int t) {
	double total_flow = 0.0;
	while (1) {
		double new_flow = bfs(s, t);
		if (new_flow < 0) {
            break; // 没有增广路径，算法结束
		}
		total_flow += new_flow;

		// 更新残余网络
		int v = t;
		while (v != s) {
			int u = parent[v];
			flow[u][v] += new_flow;
			flow[v][u] -= new_flow; // 反向边
			v = u;
		}
	}
	return total_flow;
}

//最小割
pair<S, S> STGraph::minCut() {
	int s = 0; int t = 1;
    maxFlow(s, t);

	vector<bool> visited(V.size(), false);
	queue<int> q;
	q.push(s);
	visited[s] = true;

	while (!q.empty()) {
		int u = q.front();
		q.pop();
		for (int v = 0; v < V.size(); v++) {
			if (!visited[v] && capacity[u][v] - flow[u][v] > 0) {
				visited[v] = true;
				q.push(v);
			}
		}
	}

	S A, B;
	for (int i = 0; i < V.size(); i++) {
		if (visited[i]) {
			if (i>=2 && i < nc+2) {
				A.push_back(V[i]);
			}
		}
		else {
			if (i >= 2 && i < nc + 2) {
				B.push_back(V[i]);
			}
		}
	}
	return { A, B };
}


