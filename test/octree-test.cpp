#include <gtest/gtest.h>
#include <boost/random.hpp>
#include <map>
#include <queue>
#include <string>

#include "../Octree.hpp"

namespace
{

class Point3f
{
 public:
  Point3f(float x, float y, float z) : x(x), y(y), z(z)
  {
  }

  float x, y, z;
};

// simple bruteforce search.
template <typename PointT>
class NaiveNeighborSearch
{
 public:
  void initialize(const std::vector<PointT>& points)
  {
    data_ = &points;
  }

  template <typename Distance>
  uint32_t findNeighbor(const PointT& query, float minDistance = -1.0f)
  {
    const std::vector<PointT>& pts = *data_;
    if (pts.size() == 0) return -1;

    float maxDistance = std::numeric_limits<float>::infinity();
    float sqrMinDistance = (minDistance < 0) ? minDistance : Distance::sqr(minDistance);
    uint32_t resultIndex = -1;
    for (uint32_t i = 0; i < pts.size(); ++i)
    {
      float dist = Distance::compute(query, pts[i]);
      if ((dist > sqrMinDistance) && (dist < maxDistance))
      {
        maxDistance = dist;
        resultIndex = i;
      }
    }

    return resultIndex;
  }

  template <typename Distance>
  void radiusNeighbors(const PointT& query, float radius, std::vector<uint32_t>& resultIndices)
  {
    const std::vector<PointT>& pts = *data_;
    resultIndices.clear();
    float sqrRadius = Distance::sqr(radius);

    for (uint32_t i = 0; i < pts.size(); ++i)
    {
      if (Distance::compute(query, pts[i]) < sqrRadius)
      {
        resultIndices.push_back(i);
      }
    }
  }

 protected:
  const std::vector<PointT>* data_;
};

// The fixture for testing class Foo.
class OctreeTest : public ::testing::Test
{
 public:
  typedef unibn::Octree<Point3f>::Octant Octant;

 protected:
  // helper methods to access the protected parts of octree for consistency
  // checks.
  template <typename PointT>
  const typename unibn::Octree<PointT>::Octant* getRoot(const unibn::Octree<PointT>& oct)
  {
    return oct.root_;
  }

  template <typename PointT>
  const std::vector<uint32_t>& getSuccessors(const unibn::Octree<PointT>& oct)
  {
    return oct.successors_;
  }

  template <typename Distance>
  bool overlaps(const Point3f& query, float radius, float sqRadius, const Octant* o)
  {
    return unibn::Octree<Point3f>::template overlaps<Distance>(query, radius, sqRadius, o);
  }

  template <typename Distance>
  uint32_t overlappingChildren(const Point3f& query, float radius, float sqRadius, const Octant* o)
  {
    return unibn::Octree<Point3f>::template overlappingChildren<Distance>(query, radius, sqRadius, o);
  }
};

template <typename PointT>
void randomPoints(std::vector<PointT>& pts, uint32_t N, uint32_t seed = 0)
{
  boost::mt11213b mtwister(seed);
  boost::uniform_01<> gen;
  pts.clear();
  pts.reserve(N);
  // generate N random points in [-5.0,5.0] x [-5.0,5.0] x [-5.0,5.0]...
  for (uint32_t i = 0; i < N; ++i)
  {
    float x = 10.0f * gen(mtwister) - 5.0f;
    float y = 10.0f * gen(mtwister) - 5.0f;
    float z = 10.0f * gen(mtwister) - 5.0f;

    pts.push_back(Point3f(x, y, z));
  }
}

TEST_F(OctreeTest, Initialize)
{

  uint32_t N = 1000;
  unibn::OctreeParams params;
  params.bucketSize = 16;

  unibn::Octree<Point3f> oct;

  const Octant* root = getRoot(oct);
  const std::vector<uint32_t>& successors = getSuccessors(oct);

  ASSERT_EQ(0, root);

  std::vector<Point3f> points;
  randomPoints(points, N, 1337);

  oct.initialize(points, params);

  root = getRoot(oct);

  // check first some pre-requisits.
  ASSERT_EQ(true, (root != 0));
  ASSERT_EQ(N, successors.size());

  std::vector<uint32_t> elementCount(N, 0);
  uint32_t idx = root->start;
  for (uint32_t i = 0; i < N; ++i)
  {
    ASSERT_LT(idx, N);
    ASSERT_LE(successors[idx], N);
    elementCount[idx] += 1;
    ASSERT_EQ(1, elementCount[idx]);
    idx = successors[idx];
  }

  // check that each index was found.
  for (uint32_t i = 0; i < N; ++i)
  {
    ASSERT_EQ(1, elementCount[i]);
  }

  // test if each Octant contains only points inside the octant and child
  // octants have only real subsets of parents!
  std::queue<const Octant*> queue;
  queue.push(root);
  std::vector<int32_t> assignment(N, -1);

  while (!queue.empty())
  {
    const Octant* octant = queue.front();
    queue.pop();

    // check points.
    ASSERT_LT(octant->start, N);

    // test if each point assigned to a octant really is inside the octant.

    uint32_t idx = octant->start;
    uint32_t lastIdx = octant->start;
    for (uint32_t i = 0; i < octant->size; ++i)
    {
      float x = points[idx].x - octant->x;
      float y = points[idx].y - octant->y;
      float z = points[idx].z - octant->z;

      ASSERT_LE(std::abs(x), octant->extent);
      ASSERT_LE(std::abs(y), octant->extent);
      ASSERT_LE(std::abs(z), octant->extent);
      assignment[idx] = -1;  // reset of child assignments.
      lastIdx = idx;
      idx = successors[idx];
    }
    ASSERT_EQ(octant->end, lastIdx);

    bool shouldBeLeaf = true;
    Octant* firstchild = 0;
    Octant* lastchild = 0;
    uint32_t pointSum = 0;

    for (uint32_t c = 0; c < 8; ++c)
    {
      Octant* child = octant->child[c];
      if (child == 0) continue;
      shouldBeLeaf = false;

      // child nodes should have start end intervals, which are true subsets of
      // the parent.
      if (firstchild == 0) firstchild = child;
      // the child nodes should have intervals, where succ(e_{c-1}) == s_{c},
      // and \sum_c size(c) = parent size!
      if (lastchild != 0) ASSERT_EQ(child->start, successors[lastchild->end]);

      pointSum += child->size;
      lastchild = child;
      uint32_t idx = child->start;
      for (uint32_t i = 0; i < child->size; ++i)
      {
        // check if points are uniquely assigned to single child octant.
        ASSERT_EQ(-1, assignment[idx]);
        assignment[idx] = c;
        idx = successors[idx];
      }

      queue.push(child);
    }

    // consistent start/end of octant and its first and last children.
    if (firstchild != 0) ASSERT_EQ(octant->start, firstchild->start);
    if (lastchild != 0) ASSERT_EQ(octant->end, lastchild->end);

    // check leafs flag.
    ASSERT_EQ(shouldBeLeaf, octant->isLeaf);
    ASSERT_EQ((octant->size <= params.bucketSize), octant->isLeaf);

    // test if every point is assigned to a child octant.
    if (!octant->isLeaf)
    {
      ASSERT_EQ(octant->size, pointSum);
      uint32_t idx = octant->start;
      for (uint32_t i = 0; i < octant->size; ++i)
      {
        ASSERT_GT(assignment[idx], -1);
        idx = successors[idx];
      }
    }
  }
}

TEST_F(OctreeTest, Initialize_minExtent)
{

  uint32_t N = 1000;
  unibn::OctreeParams params;
  params.bucketSize = 16;
  params.minExtent = 1.0f;

  unibn::Octree<Point3f> oct;

  const Octant* root = getRoot(oct);
  const std::vector<uint32_t>& successors = getSuccessors(oct);

  ASSERT_EQ(0, root);

  std::vector<Point3f> points;
  randomPoints(points, N, 1337);

  oct.initialize(points, params);

  root = getRoot(oct);

  // check first some pre-requisits.
  ASSERT_EQ(true, (root != 0));
  ASSERT_EQ(N, successors.size());

  std::vector<uint32_t> elementCount(N, 0);
  uint32_t idx = root->start;
  for (uint32_t i = 0; i < N; ++i)
  {
    ASSERT_LT(idx, N);
    ASSERT_LE(successors[idx], N);
    elementCount[idx] += 1;
    ASSERT_EQ(1, elementCount[idx]);
    idx = successors[idx];
  }

  // check that each index was found.
  for (uint32_t i = 0; i < N; ++i)
  {
    ASSERT_EQ(1, elementCount[i]);
  }

  // test if each Octant contains only points inside the octant and child
  // octants have only real subsets of parents!
  std::queue<const Octant*> queue;
  queue.push(root);
  std::vector<int32_t> assignment(N, -1);

  while (!queue.empty())
  {
    const Octant* octant = queue.front();
    queue.pop();

    // check points.
    ASSERT_LT(octant->start, N);

    // test if each point assigned to a octant really is inside the octant.

    uint32_t idx = octant->start;
    uint32_t lastIdx = octant->start;
    for (uint32_t i = 0; i < octant->size; ++i)
    {
      float x = points[idx].x - octant->x;
      float y = points[idx].y - octant->y;
      float z = points[idx].z - octant->z;

      ASSERT_LE(std::abs(x), octant->extent);
      ASSERT_LE(std::abs(y), octant->extent);
      ASSERT_LE(std::abs(z), octant->extent);
      assignment[idx] = -1;  // reset of child assignments.
      lastIdx = idx;
      idx = successors[idx];
    }
    ASSERT_EQ(octant->end, lastIdx);

    bool shouldBeLeaf = true;
    Octant* firstchild = 0;
    Octant* lastchild = 0;
    uint32_t pointSum = 0;

    for (uint32_t c = 0; c < 8; ++c)
    {
      Octant* child = octant->child[c];
      if (child == 0) continue;
      shouldBeLeaf = false;

      // child nodes should have start end intervals, which are true subsets of
      // the parent.
      if (firstchild == 0) firstchild = child;
      // the child nodes should have intervals, where succ(e_{c-1}) == s_{c},
      // and \sum_c size(c) = parent size!
      if (lastchild != 0) ASSERT_EQ(child->start, successors[lastchild->end]);

      pointSum += child->size;
      lastchild = child;
      uint32_t idx = child->start;
      for (uint32_t i = 0; i < child->size; ++i)
      {
        // check if points are uniquely assigned to single child octant.
        ASSERT_EQ(-1, assignment[idx]);
        assignment[idx] = c;
        idx = successors[idx];
      }

      queue.push(child);
    }

    // consistent start/end of octant and its first and last children.
    if (firstchild != 0) ASSERT_EQ(octant->start, firstchild->start);
    if (lastchild != 0) ASSERT_EQ(octant->end, lastchild->end);

    // check leafs flag.
    ASSERT_EQ(shouldBeLeaf, octant->isLeaf);
    ASSERT_EQ((octant->size <= params.bucketSize || octant->extent < 2.0f * params.minExtent), octant->isLeaf);
    ASSERT_GE(octant->extent, params.minExtent);

    // test if every point is assigned to a child octant.
    if (!octant->isLeaf)
    {
      ASSERT_EQ(octant->size, pointSum);
      uint32_t idx = octant->start;
      for (uint32_t i = 0; i < octant->size; ++i)
      {
        ASSERT_GT(assignment[idx], -1);
        idx = successors[idx];
      }
    }
  }
}

TEST_F(OctreeTest, FindNeighbor)
{
  // compare with bruteforce search.
  uint32_t N = 1000;

  boost::mt11213b mtwister(1234);
  boost::uniform_int<> uni_dist(0, N - 1);

  std::vector<Point3f> points;
  randomPoints(points, N, 1234);

  NaiveNeighborSearch<Point3f> bruteforce;
  bruteforce.initialize(points);
  unibn::Octree<Point3f> octree;
  octree.initialize(points);

  for (uint32_t i = 0; i < 10; ++i)
  {
    uint32_t index = uni_dist(mtwister);
    const Point3f& query = points[index];

    // allow self-match
    ASSERT_EQ(index, bruteforce.findNeighbor<unibn::L2Distance<Point3f> >(query));
    ASSERT_EQ(bruteforce.findNeighbor<unibn::L2Distance<Point3f> >(query),
              octree.findNeighbor<unibn::L2Distance<Point3f> >(query));

    // disallow self-match
    uint32_t bfneighbor = bruteforce.findNeighbor<unibn::L2Distance<Point3f> >(query, 0.0f);
    uint32_t octneighbor = octree.findNeighbor<unibn::L2Distance<Point3f> >(query, 0.0f);

    ASSERT_EQ(bruteforce.findNeighbor<unibn::L2Distance<Point3f> >(query, 0.3f),
              octree.findNeighbor<unibn::L2Distance<Point3f> >(query, 0.3f));
  }
}

template <typename T>
bool similarVectors(std::vector<T>& vec1, std::vector<T>& vec2)
{
  if (vec1.size() != vec2.size())
  {
    std::cout << "expected size = " << vec1.size() << ", but got size = " << vec2.size() << std::endl;
    return false;
  }

  for (uint32_t i = 0; i < vec1.size(); ++i)
  {
    bool found = false;
    for (uint32_t j = 0; j < vec2.size(); ++j)
    {
      if (vec1[i] == vec2[j])
      {
        found = true;
        break;
      }
    }
    if (!found)
    {
      std::cout << i << "-th element (" << vec1[i] << ") not found." << std::endl;
      return false;
    }
  }

  return true;
}

TEST_F(OctreeTest, RadiusNeighbors)
{
  uint32_t N = 1000;

  boost::mt11213b mtwister(1234);
  boost::uniform_int<> uni_dist(0, N - 1);

  std::vector<Point3f> points;
  randomPoints(points, N, 1234);

  NaiveNeighborSearch<Point3f> bruteforce;
  bruteforce.initialize(points);
  unibn::Octree<Point3f> octree;
  octree.initialize(points);

  float radii[4] = {0.5, 1.0, 2.0, 5.0};

  for (uint32_t r = 0; r < 4; ++r)
  {
    for (uint32_t i = 0; i < 10; ++i)
    {
      std::vector<uint32_t> neighborsBruteforce;
      std::vector<uint32_t> neighborsOctree;

      const Point3f& query = points[uni_dist(mtwister)];

      bruteforce.radiusNeighbors<unibn::L2Distance<Point3f> >(query, radii[r], neighborsBruteforce);
      octree.radiusNeighbors<unibn::L2Distance<Point3f> >(query, radii[r], neighborsOctree);
      ASSERT_EQ(true, similarVectors(neighborsBruteforce, neighborsOctree));

      bruteforce.radiusNeighbors<unibn::L1Distance<Point3f> >(query, radii[r], neighborsBruteforce);
      octree.radiusNeighbors<unibn::L1Distance<Point3f> >(query, radii[r], neighborsOctree);

      ASSERT_EQ(true, similarVectors(neighborsBruteforce, neighborsOctree));

      bruteforce.radiusNeighbors<unibn::MaxDistance<Point3f> >(query, radii[r], neighborsBruteforce);
      octree.radiusNeighbors<unibn::MaxDistance<Point3f> >(query, radii[r], neighborsOctree);

      ASSERT_EQ(true, similarVectors(neighborsBruteforce, neighborsOctree));
    }
  }
}

TEST_F(OctreeTest, OverlapTest)
{
  Octant octant;

  octant.x = 1.0f;
  octant.y = 1.0f;
  octant.z = 1.0f;
  octant.extent = 0.5f;

  // completely inside
  Point3f query(1.25, 1.25, 0.5);
  float radius = 1.0f;

  ASSERT_TRUE(overlaps<unibn::L2Distance<Point3f> >(query, radius, radius * radius, &octant));

  // faces of octant.
  query = Point3f(1.75, 1.0, 1.0);
  radius = 0.5f;

  ASSERT_TRUE(overlaps<unibn::L2Distance<Point3f> >(query, radius, radius * radius, &octant));

  query = Point3f(1.0, 1.75, 1.0);
  ASSERT_TRUE(overlaps<unibn::L2Distance<Point3f> >(query, radius, radius * radius, &octant));

  query = Point3f(1.0, 1.0, 1.75);
  ASSERT_TRUE(overlaps<unibn::L2Distance<Point3f> >(query, radius, radius * radius, &octant));

  query = Point3f(1.0, 1.0, 2.75);
  ASSERT_FALSE(overlaps<unibn::L2Distance<Point3f> >(query, radius, radius * radius, &octant));

  // Edge cases:
  query = Point3f(1.65, 1.65, 1.25);
  ASSERT_TRUE(overlaps<unibn::L2Distance<Point3f> >(query, radius, radius * radius, &octant));

  query = Point3f(1.25, 1.65, 1.65);
  ASSERT_TRUE(overlaps<unibn::L2Distance<Point3f> >(query, radius, radius * radius, &octant));

  query = Point3f(1.65, 1.25, 1.75);
  ASSERT_TRUE(overlaps<unibn::L2Distance<Point3f> >(query, radius, radius * radius, &octant));

  query = Point3f(1.9, 1.25, 1.9);
  ASSERT_FALSE(overlaps<unibn::L2Distance<Point3f> >(query, radius, radius * radius, &octant));

  query = Point3f(1.25, 1.9, 1.9);
  ASSERT_FALSE(overlaps<unibn::L2Distance<Point3f> >(query, radius, radius * radius, &octant));

  query = Point3f(1.9, 1.9, 1.25);
  ASSERT_FALSE(overlaps<unibn::L2Distance<Point3f> >(query, radius, radius * radius, &octant));

  // corner cases:
  query = Point3f(1.65, 1.65, 1.65);
  ASSERT_TRUE(overlaps<unibn::L2Distance<Point3f> >(query, radius, radius * radius, &octant));

  query = Point3f(1.95, 1.95, 1.95);
  ASSERT_FALSE(overlaps<unibn::L2Distance<Point3f> >(query, radius, radius * radius, &octant));

  // edge special case, see Issue #3 -- Edge
  octant.x = 0.025;
  octant.y = -0.025;
  octant.z = -0.025;
  octant.extent = 0.025;

  query = Point3f(0.025, 0.025, 0.025);
  radius = 0.025;

  ASSERT_FALSE(overlaps<unibn::L2Distance<Point3f> >(query, radius, radius * radius, &octant));
}

TEST_F(OctreeTest, L2DistancePrecisionAndEdgeCases)
{
  // Exact values and double-accumulated rounding.
  ASSERT_FLOAT_EQ(169.0f, unibn::L2Distance<Point3f>::norm(3.0f, 4.0f, 12.0f));
  ASSERT_FLOAT_EQ(169.0f, unibn::L2Distance<Point3f>::compute(Point3f(1.0f, 2.0f, 3.0f), Point3f(4.0f, 6.0f, 15.0f)));

  // Values where double-precision squaring and accumulation differ from float-only squaring:
  // in float, a*a + b*b + c*c rounds intermediate squares and sum differently from double.
  const float a = 3.1f;
  const float b = 3.3f;
  const float c = 3.7f;
  const double expected = static_cast<double>(a) * a + static_cast<double>(b) * b + static_cast<double>(c) * c;
  const float floatOnly = a * a + b * b + c * c;
  ASSERT_NE(static_cast<float>(expected), floatOnly);
  ASSERT_EQ(static_cast<float>(expected), unibn::L2Distance<Point3f>::norm(a, b, c));
  ASSERT_EQ(static_cast<float>(expected),
            unibn::L2Distance<Point3f>::compute(Point3f(a, b, c), Point3f(0.0f, 0.0f, 0.0f)));

  // Signed zero, subnormals, infinity, and NaN (C++03-compatible checks).
  ASSERT_EQ(0.0f, unibn::L2Distance<Point3f>::norm(-0.0f, 0.0f, -0.0f));
  const float tiny = std::numeric_limits<float>::denorm_min();
  ASSERT_EQ(0.0f, unibn::L2Distance<Point3f>::norm(tiny, tiny, tiny));
  const float inf = std::numeric_limits<float>::infinity();
  ASSERT_EQ(inf, unibn::L2Distance<Point3f>::norm(-inf, 0.0f, 0.0f));
  const float nan = std::numeric_limits<float>::quiet_NaN();
  const float nanNorm = unibn::L2Distance<Point3f>::norm(nan, 1.0f, 2.0f);
  ASSERT_TRUE(nanNorm != nanNorm);
  const float nanComp = unibn::L2Distance<Point3f>::compute(Point3f(nan, 0.0f, 0.0f), Point3f(0.0f, 0.0f, 0.0f));
  ASSERT_TRUE(nanComp != nanComp);
}

TEST_F(OctreeTest, RadiusNeighborsDistancesAndChildCulling)
{
  // Empty and single-point octrees.
  unibn::Octree<Point3f> emptyOctree;
  std::vector<uint32_t> emptyIdx;
  std::vector<float> emptyDist;
  emptyOctree.radiusNeighbors<unibn::L2Distance<Point3f> >(Point3f(0.0f, 0.0f, 0.0f), 1.0f, emptyIdx, emptyDist);
  ASSERT_TRUE(emptyIdx.empty());
  ASSERT_TRUE(emptyDist.empty());

  std::vector<Point3f> singlePt;
  singlePt.push_back(Point3f(1.0f, -2.0f, 3.0f));
  unibn::Octree<Point3f> singleOctree;
  singleOctree.initialize(singlePt);
  singleOctree.radiusNeighbors<unibn::L2Distance<Point3f> >(Point3f(1.0f, -2.0f, 3.0f), 0.5f, emptyIdx, emptyDist);
  ASSERT_EQ(1u, emptyIdx.size());
  ASSERT_EQ(0u, emptyIdx[0]);
  ASSERT_EQ(0.0f, emptyDist[0]);

  // Dense random cloud exercising partial overlap culling and full contains pruning across norms.
  uint32_t N = 1500;
  std::vector<Point3f> points;
  randomPoints(points, N, 4242);

  NaiveNeighborSearch<Point3f> bruteforce;
  bruteforce.initialize(points);
  unibn::Octree<Point3f> octree;
  octree.initialize(points, unibn::OctreeParams(16, false, 0.0f));

  // Verify overlappingChildren matches per-child overlaps() across every internal node.
  const Octant* root = getRoot(octree);
  ASSERT_TRUE(root != 0);
  {
    std::queue<const Octant*> q;
    q.push(root);
    const Point3f probes[3] = {Point3f(0.0f, 0.0f, 0.0f), Point3f(2.5f, -1.75f, 3.1f), Point3f(-4.9f, 4.9f, -4.9f)};
    const float probeRadii[3] = {0.35f, 1.5f, 4.0f};
    while (!q.empty())
    {
      const Octant* node = q.front();
      q.pop();
      if (node->isLeaf) continue;
      for (uint32_t p = 0; p < 3; ++p)
      {
        for (uint32_t r = 0; r < 3; ++r)
        {
          float rad = probeRadii[r];
          uint32_t expectedL2 = 0;
          uint32_t expectedL1 = 0;
          for (uint32_t c = 0; c < 8; ++c)
          {
            if (node->child[c] == 0) continue;
            if (overlaps<unibn::L2Distance<Point3f> >(probes[p], rad, rad * rad, node->child[c]))
              expectedL2 |= (1u << c);
            if (overlaps<unibn::L1Distance<Point3f> >(probes[p], rad, rad, node->child[c])) expectedL1 |= (1u << c);
          }
          ASSERT_EQ(expectedL2, overlappingChildren<unibn::L2Distance<Point3f> >(probes[p], rad, rad * rad, node));
          ASSERT_EQ(expectedL1, overlappingChildren<unibn::L1Distance<Point3f> >(probes[p], rad, rad, node));
        }
      }
      // Exact face-tangent probe: query sits at distance == radius from child 0's +x face (num_less_extent == 2).
      if (node->child[0] != 0)
      {
        const Octant* ch0 = node->child[0];
        const float rad = 0.5f;
        const Point3f faceTangent(ch0->x + ch0->extent + rad, ch0->y, ch0->z);
        uint32_t expectedFace = 0;
        for (uint32_t c = 0; c < 8; ++c)
        {
          if (node->child[c] != 0 && overlaps<unibn::L2Distance<Point3f> >(faceTangent, rad, rad * rad, node->child[c]))
            expectedFace |= (1u << c);
        }
        ASSERT_EQ(expectedFace, overlappingChildren<unibn::L2Distance<Point3f> >(faceTangent, rad, rad * rad, node));
      }
      for (uint32_t c = 0; c < 8; ++c)
      {
        if (node->child[c] != 0) q.push(node->child[c]);
      }
    }
  }

  boost::mt11213b mtwister(9001);
  boost::uniform_int<> uni_dist(0, N - 1);
  const float radii[5] = {0.0f, 0.35f, 1.25f, 3.0f, 9.5f};

  for (uint32_t r = 0; r < 5; ++r)
  {
    for (uint32_t i = 0; i < 15; ++i)
    {
      const Point3f& query = points[uni_dist(mtwister)];
      std::vector<uint32_t> bfIdx;
      std::vector<uint32_t> octIdx;
      std::vector<float> octDist;

      // 3-arg and 4-arg L2
      bruteforce.radiusNeighbors<unibn::L2Distance<Point3f> >(query, radii[r], bfIdx);
      octree.radiusNeighbors<unibn::L2Distance<Point3f> >(query, radii[r], octIdx);
      ASSERT_TRUE(similarVectors(bfIdx, octIdx));

      octree.radiusNeighbors<unibn::L2Distance<Point3f> >(query, radii[r], octIdx, octDist);
      ASSERT_TRUE(similarVectors(bfIdx, octIdx));
      ASSERT_EQ(octIdx.size(), octDist.size());
      for (uint32_t k = 0; k < octIdx.size(); ++k)
      {
        ASSERT_EQ(unibn::L2Distance<Point3f>::compute(query, points[octIdx[k]]), octDist[k]);
      }

      // 4-arg L1
      bruteforce.radiusNeighbors<unibn::L1Distance<Point3f> >(query, radii[r], bfIdx);
      octree.radiusNeighbors<unibn::L1Distance<Point3f> >(query, radii[r], octIdx, octDist);
      ASSERT_TRUE(similarVectors(bfIdx, octIdx));
      ASSERT_EQ(octIdx.size(), octDist.size());
      for (uint32_t k = 0; k < octIdx.size(); ++k)
      {
        ASSERT_EQ(unibn::L1Distance<Point3f>::compute(query, points[octIdx[k]]), octDist[k]);
      }

      // 4-arg Max
      bruteforce.radiusNeighbors<unibn::MaxDistance<Point3f> >(query, radii[r], bfIdx);
      octree.radiusNeighbors<unibn::MaxDistance<Point3f> >(query, radii[r], octIdx, octDist);
      ASSERT_TRUE(similarVectors(bfIdx, octIdx));
      ASSERT_EQ(octIdx.size(), octDist.size());
      for (uint32_t k = 0; k < octIdx.size(); ++k)
      {
        ASSERT_EQ(unibn::MaxDistance<Point3f>::compute(query, points[octIdx[k]]), octDist[k]);
      }
    }
  }
}
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
