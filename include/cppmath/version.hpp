#pragma once

/**
 * @file version.hpp
 * @brief The version of cppmath, following semantic versioning. While the major version is 0, a minor release may
 *        change the API; CHANGELOG.md lists the changes.
 */

#define CPPMATH_VERSION_MAJOR 0
#define CPPMATH_VERSION_MINOR 1
#define CPPMATH_VERSION_PATCH 0

/// The version as one number, 10000 major + 100 minor + patch, for `#if CPPMATH_VERSION >= 100` (0.1.0 or later).
#define CPPMATH_VERSION (CPPMATH_VERSION_MAJOR * 10000 + CPPMATH_VERSION_MINOR * 100 + CPPMATH_VERSION_PATCH)

/// The version as text, "major.minor.patch".
#define CPPMATH_VERSION_STRING "0.1.0"
