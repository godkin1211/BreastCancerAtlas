import { Children, isValidElement, useContext, useMemo, useState } from 'react';
import { InformationContext } from './informationContext.js';

export function InfoScope({ children }) {
  const [host, setHost] = useState(null);
  const context = useMemo(() => ({ host, setHost }), [host]);
  return <InformationContext.Provider value={context}>{children}</InformationContext.Provider>;
}

export function InfoHeading({ children }) {
  const context = useContext(InformationContext);
  return (
    <div className="information-heading">
      {children}
      <div className="information-slot" ref={context?.setHost} />
    </div>
  );
}

// Keep labels associated with their controls; the help button is a sibling, not
// an interactive descendant of the label.
export function InfoField({ children, className = 'field-group', ...props }) {
  const items = Children.toArray(children);
  const headingIndex = items.findIndex((child) => isValidElement(child) && ['label', 'span'].includes(child.type));
  return (
    <InfoScope>
      <div className={className} {...props}>
        {items.map((child, index) => {
          if (index === headingIndex) {
            return <InfoHeading key={child.key}>{child}</InfoHeading>;
          }
          return child;
        })}
      </div>
    </InfoScope>
  );
}
