---
name: Pull Request
about: Submit a pull request to VCFForge
title: ''
labels: ''
assignees: ''

---

## Description

Briefly describe the changes in this pull request.

## Type of Change

Please check the relevant option(s):

- [ ] 🐛 Bug fix (non-breaking change which fixes an issue)
- [ ] ✨ New feature (non-breaking change which adds functionality)
- [ ] 💥 Breaking change (fix or feature that would cause existing functionality to not work as expected)
- [ ] 📚 Documentation update
- [ ] 🔧 Refactoring (no functional changes)
- [ ] ⚡ Performance improvement
- [ ] 🧪 Test additions or improvements
- [ ] 🔨 Build/CI changes

## Related Issues

Closes #[issue_number]

Fixes #[issue_number]

Related to #[issue_number]

## Changes Made

### Modified Files

List the files that were modified:

- `vcfforge/module/file.mojo` - Description of changes
- `tests/test_file.mojo` - Description of changes
- `docs/file.md` - Description of changes

### New Files

List any new files added:

- `vcfforge/module/new_file.mojo` - Purpose of the file
- `tests/test_new_file.mojo` - Purpose of the test

## Testing

### Tests Added

- [ ] Unit tests for new functionality
- [ ] Integration tests for workflows
- [ ] Benchmark tests for performance-critical code

### Test Results

```bash
$ make test
# Paste test output here
```

### Test Coverage

```bash
# If applicable, show coverage report
```

## Performance Impact

### Benchmarks

If this PR affects performance, include benchmark results:

```bash
$ make bench
# Before: X seconds, Y MB memory
# After:  Z seconds, W MB memory
```

### Memory Usage

- [ ] Memory usage remains within 2GB limit
- [ ] No new memory leaks introduced
- [ ] Streaming patterns maintained (no full-file loading)

## Checklist

### Code Quality

- [ ] My code follows the Mojo coding standards in [CONTRIBUTING.md](../CONTRIBUTING.md)
- [ ] I have performed a self-review of my own code
- [ ] I have commented my code, particularly in hard-to-understand areas
- [ ] My code includes appropriate docstrings

### Testing

- [ ] I have added tests that prove my fix is effective or that my feature works
- [ ] New and existing unit tests pass locally with my changes
- [ ] I have tested with the sample data in `data/sample.vcf`

### Documentation

- [ ] I have made corresponding changes to the documentation
- [ ] I have updated the CHANGELOG.md
- [ ] I have added/updated docstrings for new functions/classes

### Dependencies

- [ ] My changes introduce no new dependencies
- [ ] Any new dependencies are documented and justified

### Compatibility

- [ ] My changes are backward compatible
- [ ] Any breaking changes are documented and justified

## Screenshots / Examples

If applicable, add screenshots or example output to help explain your changes.

```
Example command and output
```

## Additional Notes

Add any additional notes, concerns, or questions for reviewers.

## Reviewer Guidance

Help reviewers understand:

- **Focus areas**: What should reviewers pay special attention to?
- **Testing strategy**: How should reviewers test this?
- **Edge cases**: What edge cases were considered?

---

## For Maintainers

### Review Checklist

- [ ] Code follows project standards
- [ ] Tests are adequate
- [ ] Documentation is complete
- [ ] Performance is acceptable
- [ ] No security issues
- [ ] CHANGELOG updated

### Merge Strategy

- [ ] Squash and merge (recommended for most PRs)
- [ ] Rebase and merge (for complex feature branches)
- [ ] Create a merge commit (for release branches)
