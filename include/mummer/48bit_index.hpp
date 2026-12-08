#ifndef __48BIT_INDEX_H__
#define __48BIT_INDEX_H__

#ifdef HAVE_CONFIG
#include <config.h>
#endif

#include <cstdint>
#include <memory>
#include "48bit_iterator.hpp"

template<typename IDX>
struct fortyeight_index {
  size_t    m_size;
  uint32_t* m_base32;
  uint16_t* m_base16;

  fortyeight_index()
    : m_size(0)
    , m_base32(nullptr)
    , m_base16(nullptr)
  { }
  fortyeight_index(size_t s) : fortyeight_index() { resize(s); }
  fortyeight_index(fortyeight_index&& rhs)
    : m_size(rhs.m_size)
    , m_base32(rhs.m_base32)
    , m_base16(rhs.m_base16)
  {
    rhs.m_size   = 0;
    rhs.m_base32 = nullptr;
    rhs.m_base16 = nullptr;
  }
  fortyeight_index(const fortyeight_index& rhs) = delete;

  // Discard all data
  void resize(size_t s) {
    clear();
    std::unique_ptr<uint32_t[]> low_words(new uint32_t[s]);
    m_base16 = new uint16_t[s];
    m_base32 = low_words.release();
    m_size   = s;
  }

  std::unique_ptr<uint32_t[]> release_low_words() {
    std::unique_ptr<uint32_t[]> low_words(m_base32);
    m_base32 = nullptr;
    clear();
    return low_words;
  }

  void clear() {
    delete [] m_base32;
    delete [] m_base16;
    m_size   = 0;
    m_base32 = nullptr;
    m_base16 = nullptr;
  }

  size_t size() const { return m_size; }

  ~fortyeight_index() { clear(); }

  typedef fortyeight_iterator<IDX>       iterator;
  typedef const_fortyeight_iterator<IDX> const_iterator;

  const_iterator begin() const { return const_iterator(m_base32, m_base16); }
  iterator begin() { return iterator(m_base32, m_base16); }
  const_iterator end() const { return begin() + m_size; }
  iterator end() { return begin() + m_size; }
  const_iterator cbegin() const { return begin(); }
  const_iterator cend() const { return end(); }

  auto operator[](size_t i) -> decltype(this->begin()[i]) { return begin()[i]; }
  IDX operator[](size_t i) const { return cbegin()[i]; }
};

#endif /* __48BIT_INDEX_H__ */
