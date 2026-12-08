#include <gtest/gtest.h>
#include <gtest/test.hpp>
#include <algorithm>
#include <sstream>

#include <mummer/sparseSA.hpp>

namespace {
TEST(SparseSA, ComputeLCP) {
  const std::string seq = sequence(1000) + std::string(300, 'N') + sequence(400) + std::string(400, 'N') + sequence(500);
  const long        N   = seq.size();
  const auto        sa  = mummer::mummer::sparseSA::create_auto(seq.c_str(), N, 10, true);

  EXPECT_EQ((unsigned int)0, sa.LCP[0]);
  for(long i = 1; i < N; ++i) {
    SCOPED_TRACE(::testing::Message() << "i:" << i);
    EXPECT_GE(N, sa.SA[i] + sa.LCP[i]);
    EXPECT_GE(N, sa.SA[i - 1] + sa.LCP[i]);
    EXPECT_LE((unsigned int)0, sa.LCP[i]);
    EXPECT_EQ(seq.substr(sa.SA[i-1], sa.LCP[i]), seq.substr(sa.SA[i], sa.LCP[i]));
    SCOPED_TRACE(::testing::Message() << "SA[i-1]:" << sa.SA[i-1] << " SA[i]:" << sa.SA[i] << " LCP[i]:" << sa.LCP[i]);
    if(sa.SA[i - 1] + sa.LCP[i] + 1 < N && sa.SA[i] + sa.LCP[i] + 1 < N) {
      EXPECT_NE(seq[sa.SA[i - 1] + sa.LCP[i]], seq[sa.SA[i] + sa.LCP[i]]);
    }
  }
}

void compareSA(const mummer::mummer::sparseSA& sa, const mummer::mummer::sparseSA& sa2) {
  EXPECT_EQ(sa._4column, sa2._4column);
  EXPECT_EQ(sa.K, sa2.K);
  EXPECT_EQ(sa.S.al_, sa2.S.al_);
  EXPECT_EQ(sa.S.l_, sa2.S.l_);
  EXPECT_EQ(0, memcmp(sa.S.s_, sa2.S.s_, sa.S.al_));
  EXPECT_EQ(sa.N, sa2.N);
  EXPECT_EQ(sa.logN, sa2.logN);
  EXPECT_EQ(sa.NKm1, sa2.NKm1);
  EXPECT_EQ(sa.SA.is_small, sa2.SA.is_small);
  EXPECT_EQ(sa.SA.uses_unsigned_offsets(), sa2.SA.uses_unsigned_offsets());
  ASSERT_EQ(sa.SA.size(), sa2.SA.size());
  for(size_t i = 0; i < sa.SA.size(); ++i)
    EXPECT_EQ(sa.SA[i], sa2.SA[i]);
  EXPECT_EQ(sa.ISA.is_small, sa2.ISA.is_small);
  EXPECT_EQ(sa.ISA.uses_unsigned_offsets(), sa2.ISA.uses_unsigned_offsets());
  ASSERT_EQ(sa.ISA.size(), sa2.ISA.size());
  for(size_t i = 0; i < sa.ISA.size(); ++i)
    EXPECT_EQ(sa.ISA[i], sa2.ISA[i]);
  EXPECT_TRUE(std::equal(sa.LCP.vec.cbegin(), sa.LCP.vec.cend(), sa2.LCP.vec.cbegin()));
  EXPECT_TRUE(std::equal(sa.LCP.M.cbegin(), sa.LCP.M.cend(), sa2.LCP.M.cend()));
  EXPECT_EQ(&sa2.SA, sa2.LCP.sa);
  EXPECT_TRUE(std::equal(sa.CHILD.cbegin(), sa.CHILD.cend(), sa2.CHILD.cbegin()));
  EXPECT_TRUE(std::equal(sa.KMR.cbegin(), sa.KMR.cend(), sa2.KMR.cbegin()));
  EXPECT_EQ(sa.hasChild, sa2.hasChild);
  EXPECT_EQ(sa.hasSufLink, sa2.hasSufLink);
  EXPECT_EQ(sa.hasKmer, sa2.hasKmer);
  EXPECT_EQ(sa.kMerSize, sa2.kMerSize);
  EXPECT_EQ(sa.kMerTableSize, sa2.kMerTableSize);
  EXPECT_EQ(sa.sparseMult, sa2.sparseMult);
  EXPECT_EQ(sa.nucleotidesOnly, sa2.nucleotidesOnly);
}

class SparseSATest : public ::testing::TestWithParam<bool> { };

TEST_P(SparseSATest, CompactLongLcpRanges) {
  const std::string seq = std::string(256, 'A') + "TC" + std::string(256, 'A')
    + "TG" + std::string(280, 'C') + "T" + std::string(280, 'C');
  auto sa = mummer::mummer::sparseSA::create_auto(seq.c_str(), seq.size(), 20, true, 1, GetParam());
  mummer::mummer::vec_uchar expected(sa.SA);
  for(long rank = 1; rank < sa.N; ++rank) {
    const long current = sa.SA[rank];
    const long previous = sa.SA[rank - 1];
    unsigned int length = 0;
    while(current + length < sa.N && previous + length < sa.N
          && sa.S[current + length] == sa.S[previous + length])
      ++length;
    expected.set(rank, length);
    EXPECT_EQ(length, sa.LCP[rank]);
  }
  expected.init();

  ASSERT_GT(expected.M.size(), 1u);
  EXPECT_EQ(expected.vec, sa.LCP.vec);
  EXPECT_EQ(expected.M, sa.LCP.M);
}

TEST_P(SparseSATest, SaveLoad) {
  SCOPED_TRACE(::testing::Message() << (GetParam() ? "Large" : "Small") << " SA");
  const std::string seq = sequence(10000);

  prefix_unlink prefix("test_save");

  const auto sa = mummer::mummer::sparseSA::create_auto(seq.c_str(), seq.size(), 10, true, 1, GetParam());
  EXPECT_EQ(GetParam(), sa.SA.uses_unsigned_offsets());
  EXPECT_EQ(GetParam(), sa.ISA.uses_unsigned_offsets());
  for(size_t i = 0; i < sa.SA.size(); ++i)
    EXPECT_EQ(i, sa.ISA[sa.SA[i]]);
  ASSERT_TRUE(sa.save(prefix.path));
  mummer::mummer::sparseSA sa2(seq.c_str(), seq.size(), prefix.path);
  { SCOPED_TRACE(::testing::Message() << "Loaded SA");
    compareSA(sa, sa2);
  }

  const auto sa3 = std::move(sa2);
  { SCOPED_TRACE(::testing::Message() << "Moved SA");
    compareSA(sa, sa3);
  }
} // SparseSA.SaveLoad

TEST(SparseSA, UnsignedOffsetsUseLegacyFormat) {
  using mummer::mummer::vector_32_48;
  const uint64_t unsigned_limit = uint64_t{1} << 32;
  EXPECT_TRUE(vector_32_48::fits_unsigned_offsets(unsigned_limit));
  EXPECT_FALSE(vector_32_48::fits_unsigned_offsets(unsigned_limit + 1));

  vector_32_48 compact;
  vector_32_48 wide;
  compact.resize(5000, true, true);
  wide.resize(5000, true);
  ASSERT_TRUE(compact.uses_unsigned_offsets());
  for(size_t i = 0; i < compact.size(); ++i) {
    const long rank = unsigned_limit - compact.size() + i;
    compact.set(i, rank);
    wide.set(i, rank);
    EXPECT_EQ(rank, compact[i]);
  }

  std::ostringstream compact_file;
  std::ostringstream wide_file;
  ASSERT_TRUE(compact.save(std::move(compact_file)));
  ASSERT_TRUE(wide.save(std::move(wide_file)));
  EXPECT_EQ(wide_file.str(), compact_file.str());

  vector_32_48 loaded;
  ASSERT_TRUE(loaded.load(std::istringstream(wide_file.str()), true));
  ASSERT_TRUE(loaded.uses_unsigned_offsets());
  ASSERT_EQ(compact.size(), loaded.size());
  for(size_t i = 0; i < compact.size(); ++i)
    EXPECT_EQ(compact[i], loaded[i]);

  const std::string truncated = compact_file.str().substr(0, compact_file.str().size() - 1);
  EXPECT_FALSE(loaded.load(std::istringstream(truncated), true));
  wide.set(wide.size() - 1, unsigned_limit);
  std::ostringstream high_word_file;
  ASSERT_TRUE(wide.save(std::move(high_word_file)));
  EXPECT_FALSE(loaded.load(std::istringstream(high_word_file.str()), true));

  wide.compact_sorted_offsets();
  EXPECT_FALSE(wide.uses_unsigned_offsets());
  EXPECT_EQ(unsigned_limit, wide[wide.size() - 1]);

  wide.set(wide.size() - 1, unsigned_limit - 1);
  wide.compact_sorted_offsets();
  ASSERT_TRUE(wide.uses_unsigned_offsets());
  EXPECT_EQ(0u, wide.large.size());
  EXPECT_EQ(nullptr, wide.large.m_base16);
  std::ostringstream compacted_file;
  ASSERT_TRUE(wide.save(std::move(compacted_file)));
  EXPECT_EQ(wide_file.str(), compacted_file.str());
}

INSTANTIATE_TEST_CASE_P(SparseSA, SparseSATest, ::testing::Bool());
} // empty namespace
