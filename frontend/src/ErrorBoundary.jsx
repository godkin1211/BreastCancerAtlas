import { Component } from 'react';

class ErrorBoundary extends Component {
  constructor(props) {
    super(props);
    this.state = { error: null };
  }

  static getDerivedStateFromError(error) {
    return { error };
  }

  componentDidCatch(error, info) {
    console.error('Explorer render failure', error, info);
  }

  render() {
    if (!this.state.error) return this.props.children;

    return (
      <main className="fatal-error" role="alert">
        <span>Breast Cancer Atlas</span>
        <h1>The evidence workspace could not be rendered.</h1>
        <p>
          Your query is still present in the page URL. Reload the workspace and, if the problem continues,
          include that URL when reporting the error.
        </p>
        <button type="button" onClick={() => window.location.reload()}>
          Reload workspace
        </button>
      </main>
    );
  }
}

export default ErrorBoundary;
